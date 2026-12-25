"""UCSC refGene/refSeq annotation handling and gene mapping helpers."""

from __future__ import annotations

import bisect
import gzip
import os
import re
import shutil
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Set, Tuple

from .genome import contig_key
from .species import GENOME_ALIASES, normalize_key

GENOME_FILES = (
    "{g}_refseq.ucsc",
    "{g}_refseq_clean.ucsc",
    "{g}_refseq.txt",
    "{g}_refgene.txt",
    "{g}_refgene.ucsc",
    "{g}.gtf",
    "{g}.gtf.gz",
    "{g}_annotation.gtf",
    "{g}_annotation.gtf.gz",
)

DEFAULT_COLUMNS = [
    "bin",
    "name",
    "chrom",
    "strand",
    "txStart",
    "txEnd",
    "cdsStart",
    "cdsEnd",
    "exonCount",
    "exonStarts",
    "exonEnds",
    "score",
    "name2",
    "cdsStartStat",
    "cdsEndStat",
    "exonFrames",
]


class AnnotationError(RuntimeError):
    pass


def _open_text(path: Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def resolve_annotation(
    genome: Optional[str] = None,
    annotation: Optional[str] = None,
    annotation_dir: Optional[str] = None,
) -> Path:
    """Find an annotation file.

    Search order: explicit ``--annotation``, ``--annotation-dir``, the
    ``ASTRA_ANNOTATIONS`` environment variable, the repository/package
    ``annotations`` folder, ``ROSE_HOME/annotation``, and finally the sibling
    annotation folder of an installed ``ROSE_main.py`` (legacy ROSE).
    """
    if annotation:
        p = Path(annotation).expanduser()
        if not p.is_file():
            raise AnnotationError(f"Annotation file not found: {p}")
        return p.resolve()

    if not genome:
        raise AnnotationError("Either --genome or --annotation is required")
    g = genome.strip().lower()
    if not g:
        raise AnnotationError("Empty --genome value")

    dirs: List[Path] = []
    if annotation_dir:
        dirs.append(Path(annotation_dir).expanduser())
    env_dir = (
        os.environ.get("ASTRA_ANNOTATIONS")
        or os.environ.get("ASTRA_ANNOTATION_DIR")
        # Legacy names from the former rose-ng command.
        or os.environ.get("ROSE_NG_ANNOTATIONS")
        or os.environ.get("ROSE_NG_ANNOTATION_DIR")
    )
    if env_dir:
        # Allow a path-separated list, like PATH/LD_LIBRARY_PATH.
        for part in env_dir.split(os.pathsep):
            if part.strip():
                dirs.append(Path(part).expanduser())
    here = Path(__file__).resolve()
    # repo root when running from a checkout: <repo>/src/astra/annotation.py
    dirs.append(here.parents[2] / "annotations")
    dirs.append(here.parent / "annotations")
    dirs.append(Path.cwd() / "annotations")
    dirs.append(Path.cwd() / "annotation")
    dirs.append(Path.home() / ".local" / "share" / "astra" / "annotations")
    dirs.append(Path.home() / ".local" / "share" / "rose-ng" / "annotations")
    rose_home = os.environ.get("ROSE_HOME")
    if rose_home:
        dirs.append(Path(rose_home) / "annotation")
    rose_main = shutil.which("ROSE_main.py")
    if rose_main:
        dirs.append(Path(rose_main).resolve().parent.parent / "annotation")

    alias = GENOME_ALIASES.get(normalize_key(g))
    genome_keys = [g]
    if alias and alias != g:
        genome_keys.append(alias)
    seen: Set[Path] = set()
    search_dirs: List[Path] = []
    for d in dirs:
        try:
            d = d.expanduser()
        except Exception:
            continue
        if d in seen:
            continue
        seen.add(d)
        search_dirs.append(d)
        if not d.is_dir():
            continue
        # Case-insensitive lookup, for users coming from different ROSE forks.
        # Prefer compact refGene-like tables over GTF files when both exist.
        lower_map = {
            cand.name.lower(): cand for cand in d.iterdir() if cand.is_file()
        }
        for key in genome_keys:
            for template in GENOME_FILES:
                cand = lower_map.get(template.format(g=key).lower())
                if cand is not None:
                    return cand.resolve()

    raise AnnotationError(
        f"Could not find a refSeq/GTF annotation for genome {genome!r}.\n"
        "Searched directories:\n  - "
        + "\n  - ".join(str(d) for d in search_dirs)
        + "\nPass --annotation /path/to/refseq.ucsc (or a GTF), set "
        "ASTRA_ANNOTATIONS (legacy ROSE_NG_ANNOTATIONS also works), or place "
        "<genome>_refseq.ucsc / <genome>.gtf "
        "in the repo's annotations/ folder."
    )


@dataclass
class Transcript:
    name: str
    chrom: str
    start: int
    end: int
    strand: str
    gene: str
    order: int


@dataclass
class TSS:
    gene_id: str
    chrom: str
    pos: int
    strand: str
    gene_name: str
    order: int


@dataclass
class Annotation:
    path: str
    transcripts_by_chrom: Dict[str, List[Transcript]]
    # First TSS for every transcript name (used for closest-gene distances,
    # mirroring startDict in ROSE_utils.makeStartDict).
    gene_tss_all: Dict[str, TSS]
    # TSS loci after LocusCollection-style de-duplication (used for TSS
    # enrichment/proximal/distal searches).
    tss_collection: Dict[str, TSS]
    gene_names: Dict[str, str]
    stats: Dict[str, int] = field(default_factory=dict)
    _bins: Dict[str, Tuple[int, Dict[int, List[Transcript]]]] = field(default_factory=dict, repr=False)
    _tss_sorted: Dict[str, Tuple[List[int], List[TSS]]] = field(default_factory=dict, repr=False)

    def _chrom_bins(self, chrom: str) -> Tuple[int, Dict[int, List[Transcript]]]:
        if chrom in self._bins:
            return self._bins[chrom]
        transcript_bin = 1_000_000
        bins: Dict[int, List[Transcript]] = defaultdict(list)
        for tr in self.transcripts_by_chrom.get(chrom, []):
            lo = max(0, tr.start) // transcript_bin
            hi = max(lo, tr.end) // transcript_bin
            for b in range(lo, hi + 1):
                bins[b].append(tr)
        self._bins[chrom] = (transcript_bin, dict(bins))
        return self._bins[chrom]

    def overlapping_genes(self, chrom: str, start: int, end: int) -> List[str]:
        """Transcript IDs whose transcript overlaps ``[start, end]``.

        Order follows the annotation file (the first occurrence wins when two
        transcripts have identical coordinates and strand, matching the
        LocusCollection de-duplication in the original ROSE).
        """
        transcript_bin, bins = self._chrom_bins(chrom)
        lo = max(0, start) // transcript_bin
        hi = max(lo, end) // transcript_bin
        candidates: Dict[int, Transcript] = {}
        for b in range(lo, hi + 1):
            for tr in bins.get(b, ()):
                if tr.start <= end and tr.end >= start:
                    candidates[tr.order] = tr
        # Reproduce LocusCollection.getOverlap(..., 'both') ordering:
        # '+' strand first, then '-' strand; within a strand, by the first
        # 500-bp bin hit, then by insertion (annotation) order.
        def sort_key(tr: Transcript):
            first_bin = max(start // 500, tr.start // 500)
            return (0 if tr.strand == "+" else 1, first_bin, tr.order)

        out: List[str] = []
        seen: Set[str] = set()
        for tr in sorted(candidates.values(), key=sort_key):
            if tr.name not in seen:
                seen.add(tr.name)
                out.append(tr.name)
        return out

    def _tss_sorted_for(self, chrom: str) -> Tuple[List[int], List[TSS]]:
        if chrom in self._tss_sorted:
            return self._tss_sorted[chrom]
        entries = sorted(
            (t for t in self.tss_collection.values() if t.chrom == chrom),
            key=lambda t: (t.pos, t.order),
        )
        positions = [t.pos for t in entries]
        self._tss_sorted[chrom] = (positions, entries)
        return positions, entries

    def tss_in_range(self, chrom: str, lo: int, hi: int) -> List[TSS]:
        positions, entries = self._tss_sorted_for(chrom)
        left = bisect.bisect_left(positions, lo)
        right = bisect.bisect_right(positions, hi)
        return entries[left:right]

    def proximal_genes(self, chrom: str, start: int, end: int, window: int = 50_000) -> List[str]:
        """TSS IDs with TSS within ``window`` of the enhancer boundaries."""
        hits = self.tss_in_range(chrom, start - window, end + window)
        # LocusCollection ordering for the TSS collection (window=50 bp):
        # '+' then '-', then bin (position), then insertion order.
        ordered = sorted(
            hits,
            key=lambda t: (0 if t.strand == "+" else 1, t.pos // 50, t.order),
        )
        out: List[str] = []
        seen: Set[str] = set()
        for t in ordered:
            if t.gene_id not in seen:
                seen.add(t.gene_id)
                out.append(t.gene_id)
        return out

    def nearest_tss_in_range(self, chrom: str, center: float, lo: int, hi: int) -> Optional[TSS]:
        positions, entries = self._tss_sorted_for(chrom)
        left = bisect.bisect_left(positions, lo)
        right = bisect.bisect_right(positions, hi)
        if left >= right:
            return None
        idx = bisect.bisect_left(positions, center, lo=left, hi=right)
        nearest: List[TSS] = []
        best_dist = None
        for j in (idx - 1, idx):
            if left <= j < right:
                t = entries[j]
                d = abs(center - t.pos)
                if best_dist is None or d < best_dist:
                    best_dist = d
                    nearest = [t]
                elif d == best_dist:
                    nearest.append(t)
        if not nearest:
            return None
        # LocusCollection ordering for distal TSS candidates: strand, pos,
        # insertion order.
        return min(
            nearest,
            key=lambda t: (0 if t.strand == "+" else 1, t.pos, t.order),
        )


@dataclass
class GtfRecord:
    transcript_id: str
    gene_id: str
    gene_name: str
    chrom_raw: str
    chrom: str
    start: int
    end: int
    strand: str
    order: int


_GTF_ATTR_RE = re.compile(r'([A-Za-z0-9_]+)\s+"([^"]*)"')
_GTF_TX_RE = re.compile(r'transcript_id\s+"([^"]+)"')


def _parse_gtf_attributes(text: str) -> Dict[str, str]:
    return {k: v for k, v in _GTF_ATTR_RE.findall(text or "")}


def _gtf_gene_name(attrs: Dict[str, str], transcript_id: str) -> str:
    return (
        attrs.get("gene_name")
        or attrs.get("gene")
        or attrs.get("gene_id")
        or attrs.get("transcript_name")
        or transcript_id
    )


def parse_gtf_records(
    path: Path,
    target_tokens: Optional[Sequence[str]] = None,
    collect_exons: bool = False,
):
    """Parse Ensembl/GTF transcript records.

    GTF coordinates are 1-based inclusive; they are converted to the UCSC-like
    0-based half-open convention used by ROSE (``txStart = start - 1``,
    ``txEnd = end``).  Only transcript/exon features are inspected.
    """
    target = set(target_tokens) if target_tokens is not None else None
    records: Dict[str, GtfRecord] = {}
    record_order = 0
    exon_span: Dict[str, List[int]] = {}
    exon_first_attrs: Dict[str, str] = {}
    exons_by_tx = defaultdict(list) if collect_exons else None
    # per-transcript exon data relevant for conversion/fallback
    exon_chrom: Dict[str, Tuple[str, str, str]] = {}
    total_lines = 0
    skipped_chrom = 0
    skipped_invalid = 0
    chrom_seen: Set[str] = set()

    with _open_text(path) as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 9:
                skipped_invalid += 1
                continue
            feature = fields[2]
            if feature not in {"transcript", "exon"}:
                continue
            total_lines += 1
            chrom_raw = fields[0].strip()
            token = contig_key(chrom_raw)
            chrom_seen.add(token)
            if target is not None and token not in target:
                skipped_chrom += 1
                continue
            try:
                start = int(fields[3])
                end = int(fields[4])
            except ValueError:
                skipped_invalid += 1
                continue
            strand = fields[6].strip()
            if not token or strand not in {"+", "-"} or end < start:
                skipped_invalid += 1
                continue

            if feature == "transcript":
                attrs = _parse_gtf_attributes(fields[8])
                tx_id = attrs.get("transcript_id", "").strip()
                if not tx_id:
                    skipped_invalid += 1
                    continue
                if tx_id not in records:
                    gene_id = attrs.get("gene_id", "")
                    gene_name = _gtf_gene_name(attrs, tx_id)
                    records[tx_id] = GtfRecord(
                        transcript_id=tx_id,
                        gene_id=gene_id,
                        gene_name=gene_name,
                        chrom_raw=chrom_raw,
                        chrom=token,
                        start=start - 1,
                        end=end,
                        strand=strand,
                        order=record_order,
                    )
                    record_order += 1
            else:
                match = _GTF_TX_RE.search(fields[8] or "")
                if not match:
                    skipped_invalid += 1
                    continue
                tx_id = match.group(1)
                s0, e0 = start - 1, end
                if tx_id in exon_span:
                    if s0 < exon_span[tx_id][0]:
                        exon_span[tx_id][0] = s0
                    if e0 > exon_span[tx_id][1]:
                        exon_span[tx_id][1] = e0
                else:
                    exon_span[tx_id] = [s0, e0]
                    exon_first_attrs[tx_id] = fields[8] or ""
                    exon_chrom[tx_id] = (chrom_raw, token, strand)
                if exons_by_tx is not None:
                    exons_by_tx[tx_id].append((s0, e0))

    # If a GTF lacks explicit transcript features, reconstruct transcripts from
    # their exons.
    for tx_id, span in exon_span.items():
        if tx_id in records:
            continue
        attrs = _parse_gtf_attributes(exon_first_attrs.get(tx_id, ""))
        chrom_raw, token, strand = exon_chrom[tx_id]
        gene_id = attrs.get("gene_id", "")
        gene_name = _gtf_gene_name(attrs, tx_id)
        records[tx_id] = GtfRecord(
            transcript_id=tx_id,
            gene_id=gene_id,
            gene_name=gene_name,
            chrom_raw=chrom_raw,
            chrom=token,
            start=span[0],
            end=span[1],
            strand=strand,
            order=record_order,
        )
        record_order += 1

    ordered = sorted(records.values(), key=lambda r: r.order)
    stats = {
        "total_rows": total_lines,
        "kept_transcripts": len(ordered),
        "skipped_other_chrom": skipped_chrom,
        "skipped_invalid": skipped_invalid,
        "chroms_in_file": len(chrom_seen),
    }
    if not ordered:
        raise AnnotationError(
            f"No usable transcript records found in GTF: {path}\n"
            "Target chromosomes: "
            + (", ".join(list(target_tokens)[:10]) if target_tokens is not None else "all")
        )
    return ordered, (dict(exons_by_tx) if exons_by_tx is not None else {}), stats


def _field_index(header: Sequence[str]) -> Dict[str, int]:
    norm = {str(h).strip().lstrip("#").lower(): i for i, h in enumerate(header)}
    out: Dict[str, int] = {}
    required = {
        "name": ("name", "refseq", "transcript", "transcriptid"),
        "chrom": ("chrom", "chromosome", "chr"),
        "strand": ("strand",),
        "txstart": ("txstart", "start", "chromstart"),
        "txend": ("txend", "end", "chromend"),
        "gene": ("name2", "gene", "genename", "genesymbol", "symbol"),
    }
    for key, aliases in required.items():
        for a in aliases:
            if a in norm:
                out[key] = norm[a]
                break
    missing = [k for k in required if k not in out]
    if missing:
        raise AnnotationError(
            "Annotation is missing required columns: " + ", ".join(missing)
            + ".\nExpected a UCSC refGene/refSeq table with columns such as "
            "name, chrom, strand, txStart, txEnd, name2."
        )
    return out


def _load_gtf_annotation(
    path: Path,
    target_tokens: Sequence[str],
    keep_unmatched: bool = False,
) -> Annotation:
    records, _, stats = parse_gtf_records(
        path, target_tokens=None if keep_unmatched else target_tokens
    )
    transcripts: List[Transcript] = []
    gene_tss_all: Dict[str, TSS] = {}
    tss_collection: Dict[str, TSS] = {}
    gene_names: Dict[str, str] = {}
    seen_tss: Set[Tuple[str, int, str]] = set()
    seen_transcript_loci: Set[Tuple[str, int, int, str]] = set()
    for rec in records:
        tr = Transcript(
            rec.transcript_id, rec.chrom, rec.start, rec.end, rec.strand,
            rec.gene_name, rec.order,
        )
        key = (rec.chrom, rec.start, rec.end, rec.strand)
        if key not in seen_transcript_loci:
            seen_transcript_loci.add(key)
            transcripts.append(tr)
        gene_names.setdefault(rec.transcript_id, rec.gene_name)
        if rec.transcript_id not in gene_tss_all:
            tss_pos = rec.start if rec.strand == "+" else rec.end
            tss = TSS(
                rec.transcript_id, rec.chrom, tss_pos, rec.strand,
                rec.gene_name, rec.order,
            )
            gene_tss_all[rec.transcript_id] = tss
            tss_key = (rec.chrom, tss_pos, rec.strand)
            if tss_key not in seen_tss:
                seen_tss.add(tss_key)
                tss_collection[rec.transcript_id] = tss
    transcripts_by_chrom: Dict[str, List[Transcript]] = defaultdict(list)
    for tr in transcripts:
        transcripts_by_chrom[tr.chrom].append(tr)
    stats["unique_genes"] = len({t.gene for t in transcripts})
    stats["unique_tss"] = len(tss_collection)
    if not transcripts:
        raise AnnotationError(
            f"No usable GTF transcripts on target chromosomes.\n"
            f"Annotation: {path}\nTarget chromosome examples: "
            f"{', '.join(list(target_tokens)[:10])}"
        )
    return Annotation(
        path=str(path),
        transcripts_by_chrom=dict(transcripts_by_chrom),
        gene_tss_all=gene_tss_all,
        tss_collection=tss_collection,
        gene_names=gene_names,
        stats=stats,
    )


def load_annotation(
    path: str,
    target_tokens: Sequence[str],
    keep_unmatched: bool = False,
    annotation_format: str = "auto",
) -> Annotation:
    """Parse a UCSC refGene-style table or an Ensembl GTF, keeping targets."""
    p = Path(path)
    if not p.is_file():
        raise AnnotationError(f"Annotation file not found: {p}")
    if annotation_format == "auto":
        low = p.name.lower()
        if low.endswith((".gtf", ".gtf.gz")):
            annotation_format = "gtf"
        else:
            annotation_format = "refseq"
    if annotation_format not in {"refseq", "gtf"}:
        raise AnnotationError(f"Unknown annotation format: {annotation_format}")
    if annotation_format == "gtf":
        return _load_gtf_annotation(p, target_tokens, keep_unmatched)
    target = set(target_tokens)

    header: Optional[List[str]] = None
    first_data: Optional[str] = None
    with _open_text(p) as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            if line.startswith("#"):
                stripped = line.lstrip("#")
                if "chrom" in stripped.lower() and (
                    "txstart" in stripped.lower() or "start" in stripped.lower()
                ):
                    header = stripped.split("\t")
                    break
                continue
            if line.startswith("track") or line.startswith("browser"):
                continue
            low = line.lower()
            if "chrom" in low and "txstart" in low:
                # A header without a leading '#'.
                header = line.split("\t")
                break
            first_data = line
            break
        if header is None and first_data is None:
            raise AnnotationError(f"Annotation is empty: {p}")
        if header is None:
            header = list(DEFAULT_COLUMNS)
        idx = _field_index(header)

        def data_lines() -> Iterator[str]:
            if first_data is not None:
                yield first_data
            for raw in fh:
                line = raw.rstrip("\r\n")
                if not line.strip() or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                    continue
                yield line

        total = 0
        skipped_chrom = 0
        skipped_invalid = 0
        row_order = 0
        transcripts: List[Transcript] = []
        gene_tss_all: Dict[str, TSS] = {}
        tss_collection: Dict[str, TSS] = {}
        gene_names: Dict[str, str] = {}
        # Original ROSE creates the TSS collection from the first occurrence of
        # each transcript name.  Later duplicate TSS coordinates/strand are
        # collapsed by LocusCollection; we mimic that below.
        seen_tss: Set[Tuple[str, int, str]] = set()
        seen_transcript_loci: Set[Tuple[str, int, int, str]] = set()
        chrom_seen: Set[str] = set()

        for line in data_lines():
            total += 1
            row_order += 1
            fields = line.split("\t")
            if len(fields) < 6:
                skipped_invalid += 1
                continue
            try:
                name = fields[idx["name"]].strip()
                chrom_raw = fields[idx["chrom"]].strip()
                strand = fields[idx["strand"]].strip()
                start = int(fields[idx["txstart"]])
                end = int(fields[idx["txend"]])
                gene = fields[idx["gene"]].strip() if idx["gene"] < len(fields) else ""
            except (ValueError, IndexError):
                skipped_invalid += 1
                continue
            if not name or strand not in {"+", "-"} or end < start:
                skipped_invalid += 1
                continue
            token = contig_key(chrom_raw)
            chrom_seen.add(token)
            if token not in target:
                skipped_chrom += 1
                if not keep_unmatched:
                    continue
            if not gene:
                gene = name
            order = row_order
            tr = Transcript(name, token, start, end, strand, gene, order)
            # The original LocusCollection treats identical (chrom,start,end,
            # strand) loci as the same object.  Keep the first transcript in
            # annotation order for overlap queries.
            key = (token, start, end, strand)
            if key not in seen_transcript_loci:
                seen_transcript_loci.add(key)
                transcripts.append(tr)
            gene_names.setdefault(name, gene)
            if name not in gene_tss_all:
                tss_pos = start if strand == "+" else end
                tss = TSS(name, token, tss_pos, strand, gene, order)
                gene_tss_all[name] = tss
                # LocusCollection collapses identical TSS loci (same chrom,
                # position and strand); keep the first one in annotation order.
                tss_key_full = (token, tss_pos, strand)
                if tss_key_full not in seen_tss:
                    seen_tss.add(tss_key_full)
                    tss_collection[name] = tss

    transcripts_by_chrom: Dict[str, List[Transcript]] = defaultdict(list)
    for tr in transcripts:
        transcripts_by_chrom[tr.chrom].append(tr)
    stats = {
        "total_rows": total,
        "kept_transcripts": len(transcripts),
        "skipped_other_chrom": skipped_chrom,
        "skipped_invalid": skipped_invalid,
        "unique_genes": len({t.gene for t in transcripts}),
        "unique_tss": len(tss_collection),
        "chroms_in_file": len(chrom_seen),
    }
    if not transcripts:
        raise AnnotationError(
            f"No usable annotation transcripts on target chromosomes.\n"
            f"Annotation: {p}\nTarget chromosome examples: {', '.join(list(target_tokens)[:10])}"
        )
    return Annotation(
        path=str(p),
        transcripts_by_chrom=dict(transcripts_by_chrom),
        gene_tss_all=gene_tss_all,
        tss_collection=tss_collection,
        gene_names=gene_names,
        stats=stats,
    )
