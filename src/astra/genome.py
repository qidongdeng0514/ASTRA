"""Chromosome-name harmonisation and BAM metadata.

ROSE originally required every input (BAM, peak file and UCSC annotation) to use
the same chromosome naming convention.  In practice people mix ``chr1`` and
``1``, ``chrM`` and ``MT``, and sometimes a treatment/control BAM pair produced
by different pipelines.  This module normalises names to a *token* (for
matching) and keeps a separate display name for output.

Normalisation rules
-------------------
* leading ``chr`` (any case) is ignored for matching;
* ``M``, ``MT``, ``chrM`` and ``chrMT`` all map to token ``M``;
* matching is case-insensitive;
* everything else is compared after upper-casing.

No BAM is rewritten.  Reads are fetched from each BAM using its own contig
names and mapped to the common token space.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import pysam


class GenomeError(RuntimeError):
    """Raised when chromosome names/genome builds are incompatible."""


def contig_key(name: str) -> str:
    """Return the matching token for a chromosome/contig name."""
    s = str(name).strip()
    if s.lower().startswith("chr"):
        s = s[3:]
    if not s:
        return ""
    u = s.upper()
    if u in {"M", "MT"}:
        return "M"
    return u


def is_mitochondrion(token: str) -> bool:
    return token == "M"


@dataclass
class BamInfo:
    path: str
    name: str
    mapped: int
    contigs: List[Tuple[str, int]]
    token_to_contigs: Dict[str, List[str]]
    token_lengths: Dict[str, List[int]]

    def aliases_for(self, token: str) -> List[str]:
        return self.token_to_contigs.get(token, [])


@dataclass
class Naming:
    """Resolved, harmonised chromosome naming for one run."""

    target_tokens: List[str]
    display: Dict[str, str]
    lengths: Dict[str, int]
    bams: List[BamInfo]
    output_style: str = "auto"
    ambiguity: List[str] = field(default_factory=list)

    @property
    def rank_bam(self) -> BamInfo:
        return self.bams[0]

    def target_set(self) -> set:
        return set(self.target_tokens)

    def display_for(self, token: str) -> str:
        return self.display.get(token, token)

    def aliases_for(self, bam_index: int, token: str) -> List[str]:
        return self.bams[bam_index].aliases_for(token)

    def style_summary(self) -> str:
        styles = []
        for bam in self.bams:
            names = [n for n, _ in bam.contigs]
            n_chr = sum(1 for n in names if n.lower().startswith("chr"))
            if n_chr == 0:
                styles.append(f"{bam.name}=no-chr")
            elif n_chr == len(names):
                styles.append(f"{bam.name}=chr")
            else:
                styles.append(f"{bam.name}=mixed({n_chr}/{len(names)})")
        return "; ".join(styles)


def _read_bam_info(path: str) -> BamInfo:
    p = Path(path)
    if not p.is_file():
        raise GenomeError(f"BAM file not found: {path}")
    try:
        aln = pysam.AlignmentFile(str(p), "rb")
    except Exception as exc:  # pragma: no cover - pysam error details vary
        raise GenomeError(f"Cannot open BAM {path}: {exc}") from exc
    with aln:
        if not aln.is_bam:
            raise GenomeError(f"Only indexed BAM files are supported: {path}")
        if not aln.has_index():
            raise GenomeError(
                f"BAM has no index: {path}\n"
                "Create one with: samtools index " + str(p)
            )
        contigs = list(zip(list(aln.references), [int(x) for x in aln.lengths]))
        # ``mapped`` is the same count reported by samtools flagstat's
        # "mapped" line (it includes secondary/supplementary alignments).
        mapped = int(getattr(aln, "mapped", 0) or 0)
        if mapped <= 0:
            # Fallback for older pysam releases.
            mapped = int(sum(int(s.mapped) for s in aln.get_index_statistics()))
        if mapped <= 0:
            raise GenomeError(f"BAM contains no mapped alignments: {path}")

    token_to_contigs: Dict[str, List[str]] = defaultdict(list)
    token_lengths: Dict[str, List[int]] = defaultdict(list)
    for name, length in contigs:
        key = contig_key(name)
        if not key:
            raise GenomeError(f"Invalid empty contig name in {path}")
        token_to_contigs[key].append(name)
        token_lengths[key].append(length)
    return BamInfo(
        path=str(p),
        name=p.name,
        mapped=mapped,
        contigs=contigs,
        token_to_contigs=dict(token_to_contigs),
        token_lengths=dict(token_lengths),
    )


def load_bams(paths: Sequence[str]) -> List[BamInfo]:
    names = [Path(p).name for p in paths]
    dupes = sorted({n for n in names if names.count(n) > 1})
    if dupes:
        raise GenomeError(
            "BAM basenames must be unique because they become table column names: "
            + ", ".join(dupes)
        )
    return [_read_bam_info(p) for p in paths]


def _make_display(rank_name: str, style: str) -> str:
    if style == "auto":
        return rank_name
    if style == "chr":
        if rank_name.lower().startswith("chr"):
            return "chr" + rank_name[3:]
        return "chr" + rank_name
    if style == "nochr":
        if rank_name.lower().startswith("chr"):
            return rank_name[3:]
        return rank_name
    raise ValueError(f"Unknown chromosome prefix style: {style}")


def build_naming(
    bams: Sequence[BamInfo],
    style: str = "auto",
    allow_length_mismatch: bool = False,
) -> Naming:
    """Build the common token space from the ranking BAM's header.

    The ranking (treatment) BAM defines which contigs are analysed.  Other BAMs
    may use different but equivalent names (``chr1`` vs ``1``, ``chrM`` vs
    ``MT``); their aliases are resolved through :func:`contig_key`.
    """
    if style not in {"auto", "chr", "nochr"}:
        raise ValueError(style)
    if not bams:
        raise GenomeError("At least one BAM is required")

    rank = bams[0]
    target_tokens: List[str] = []
    display: Dict[str, str] = {}
    lengths: Dict[str, int] = {}
    ambiguity: List[str] = []

    for name, length in rank.contigs:
        key = contig_key(name)
        if key not in display:
            target_tokens.append(key)
            display[key] = _make_display(name, style)
            lengths[key] = length
        elif lengths[key] != length:
            raise GenomeError(
                f"Ranking BAM has two contigs that normalise to {key!r} "
                f"with different lengths ({lengths[key]} vs {length})"
            )

    # Detect ambiguous/mixed naming inside individual BAMs.
    for bam in bams:
        for token, names in bam.token_to_contigs.items():
            if token in display and len(names) > 1:
                ambiguity.append(f"{bam.name}: {', '.join(names)} -> {token}")

    if not allow_length_mismatch:
        problems = []
        for bam in bams[1:]:
            for token in target_tokens:
                for length in bam.token_lengths.get(token, []):
                    if length != lengths[token]:
                        problems.append(
                            f"{bam.name}: {token} has length {length} "
                            f"(ranking BAM has {lengths[token]})"
                        )
        if problems:
            raise GenomeError(
                "Contig-length mismatch between BAMs; they may come from "
                "different genome builds:\n  - "
                + "\n  - ".join(problems[:20])
                + ("\n  ..." if len(problems) > 20 else "")
                + "\nUse --allow-contig-length-mismatch only if you are sure "
                "the files are compatible."
            )

    return Naming(
        target_tokens=target_tokens,
        display=display,
        lengths=lengths,
        bams=list(bams),
        output_style=style,
        ambiguity=ambiguity,
    )


def format_alias_report(naming: Naming) -> str:
    """A compact human-readable description of how names were unified."""
    lines = []
    if naming.ambiguity:
        lines.append("Multiple contigs map to one token (coverage is summed):")
        lines.extend("  - " + x for x in naming.ambiguity)
    # Show a few common chromosomes that differ between BAMs.
    differences = []
    for token in naming.target_tokens:
        names = [",".join(naming.bams[i].aliases_for(token)) for i in range(len(naming.bams))]
        if len(set(names)) > 1:
            differences.append(f"{token}: " + " | ".join(names))
    if differences:
        lines.append("Unified aliases (token: per-BAM contig names):")
        lines.extend("  - " + x for x in differences[:25])
        if len(differences) > 25:
            lines.append(f"  ... {len(differences) - 25} more")
    return "\n".join(lines)
