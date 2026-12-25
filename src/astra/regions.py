"""Peak parsing, promoter filtering and ROSE stitching."""

from __future__ import annotations

import gzip
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Set, Tuple

from .annotation import Annotation, TSS
from .genome import Naming, contig_key


class PeakError(RuntimeError):
    pass


@dataclass
class PeakRegion:
    id: str
    chrom: str
    start: int
    end: int
    strand: str
    source_index: int
    # Text placed in column 6 of the normalised GFF.  ROSE's bedToGFF uses
    # BED column 5 here, even though that column is usually a score.
    score: str = "0"

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass
class StitchedRegion:
    id: str
    chrom: str
    start: int
    end: int
    strand: str
    count: int
    seed_source_index: int
    constituents: List[PeakRegion] = field(default_factory=list)
    from_stitching: bool = True

    @property
    def length(self) -> int:
        return self.end - self.start + 1

    @property
    def constituent_size(self) -> int:
        return sum(r.length for r in self.constituents)


def _open_text(path: Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def _fields(line: str) -> List[str]:
    if "\t" in line:
        return line.rstrip("\r\n").split("\t")
    return line.split()


def _is_int(x: str) -> bool:
    try:
        int(x)
        return True
    except (TypeError, ValueError):
        return False


def _detect_format(path: Path) -> str:
    ext = path.name.lower()
    if ext.endswith((".gff", ".gff3", ".gtf")):
        ext_fmt = "gff"
    elif ext.endswith(".bed"):
        ext_fmt = "bed"
    else:
        ext_fmt = "auto"
    with _open_text(path) as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line.strip() or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue
            f = _fields(line)
            if len(f) >= 9 and _is_int(f[3]) and _is_int(f[4]):
                if not (_is_int(f[1]) and _is_int(f[2])):
                    return "gff"
                return ext_fmt if ext_fmt != "auto" else "gff"
            if len(f) >= 3 and _is_int(f[1]) and _is_int(f[2]):
                return "bed"
            break
    if ext_fmt != "auto":
        return ext_fmt
    raise PeakError(
        f"Cannot determine peak format for {path}; pass --input-format bed or gff"
    )


def parse_peaks(
    path: str,
    naming: Naming,
    fmt: str = "auto",
) -> Tuple[List[PeakRegion], Dict[str, int]]:
    """Read BED or GFF peaks, harmonise chromosomes, validate and de-duplicate.

    Coordinates are used exactly as supplied, reproducing ROSE's own
    ``bedToGFF`` behaviour (BED start/end are not shifted).
    """
    p = Path(path)
    if not p.is_file():
        raise PeakError(f"Peak file not found: {p}")
    if fmt == "auto":
        fmt = _detect_format(p)
    if fmt not in {"bed", "gff"}:
        raise PeakError(f"Unknown peak format: {fmt}")

    target = naming.target_set()
    lengths = naming.lengths
    stats = {
        "total_rows": 0,
        "kept": 0,
        "dropped_unknown_contig": 0,
        "dropped_invalid_coord": 0,
        "dropped_out_of_bounds": 0,
        "dropped_duplicate": 0,
        "renamed_duplicate_ids": 0,
        "invalid_strand": 0,
    }
    unknown_examples: List[str] = []
    raw_regions: List[PeakRegion] = []
    used_ids: Set[str] = set()
    seen_loci: Set[Tuple[str, int, int, str]] = set()
    auto_index = 0

    with _open_text(p) as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line.strip() or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue
            f = _fields(line)
            stats["total_rows"] += 1
            try:
                if fmt == "bed":
                    if len(f) < 3:
                        raise ValueError
                    chrom_raw, start, end = f[0], int(f[1]), int(f[2])
                    strand = "."
                    ident = f[3] if len(f) >= 4 else ""
                    score = f[4] if len(f) >= 5 else "0"
                else:
                    if len(f) < 5:
                        raise ValueError
                    chrom_raw = f[0]
                    start, end = int(f[3]), int(f[4])
                    strand = f[6] if len(f) >= 7 else "."
                    if strand not in {"+", "-", "."}:
                        stats["invalid_strand"] += 1
                        strand = "."
                    ident = f[1].strip() if len(f) >= 2 and f[1].strip() else (
                        f[8].strip() if len(f) >= 9 else ""
                    )
                    score = f[5] if len(f) >= 6 else "0"
            except (ValueError, IndexError):
                stats["dropped_invalid_coord"] += 1
                continue

            token = contig_key(chrom_raw)
            if not token or token not in target:
                stats["dropped_unknown_contig"] += 1
                if len(unknown_examples) < 8:
                    unknown_examples.append(chrom_raw)
                continue
            if start < 0 or end < start or (fmt == "bed" and start == end):
                stats["dropped_invalid_coord"] += 1
                continue
            if fmt == "gff" and end < start:
                stats["dropped_invalid_coord"] += 1
                continue
            chrom_len = lengths.get(token, 0)
            if chrom_len and end > chrom_len:
                stats["dropped_out_of_bounds"] += 1
                continue
            locus_key = (token, start, end, strand)
            if locus_key in seen_loci:
                stats["dropped_duplicate"] += 1
                continue
            seen_loci.add(locus_key)

            auto_index += 1
            if not ident:
                ident = f"region_{auto_index}"
            base = ident
            n = 1
            while ident in used_ids:
                n += 1
                ident = f"{base}_{n}"
                stats["renamed_duplicate_ids"] += 1
            used_ids.add(ident)
            raw_regions.append(
                PeakRegion(
                    id=ident,
                    chrom=token,
                    start=start,
                    end=end,
                    strand=strand,
                    source_index=auto_index,
                    score=score,
                )
            )

    stats["kept"] = len(raw_regions)
    if not raw_regions:
        details = ""
        if unknown_examples:
            details += f" Examples of unmatched contigs: {', '.join(unknown_examples)}"
        raise PeakError(
            f"No usable peaks found in {p} (format={fmt})."
            + details
            + "\nCheck that the peak file uses the same genome build as the BAMs."
        )
    if stats["dropped_unknown_contig"]:
        # Keep the information available to the logger in the returned stats.
        pass
    return raw_regions, stats


def stitch_regions(peaks: Sequence[PeakRegion], stitch_window: int) -> List[StitchedRegion]:
    if stitch_window < 0:
        raise PeakError("--stitch must be >= 0")
    by_chrom: Dict[str, List[PeakRegion]] = defaultdict(list)
    for p in peaks:
        by_chrom[p.chrom].append(p)

    clusters: List[StitchedRegion] = []
    for chrom, items in by_chrom.items():
        items = sorted(items, key=lambda p: (p.start, p.end, p.source_index))
        cur_start = cur_end = 0
        current: List[PeakRegion] = []

        def emit() -> None:
            if not current:
                return
            seed = min(current, key=lambda p: p.source_index)
            count = len(current)
            strand = "." if count > 1 else current[0].strand
            clusters.append(
                StitchedRegion(
                    id=f"{count}_{seed.id}_lociStitched",
                    chrom=chrom,
                    start=min(p.start for p in current),
                    end=max(p.end for p in current),
                    strand=strand,
                    count=count,
                    seed_source_index=seed.source_index,
                    constituents=list(current),
                    from_stitching=True,
                )
            )

        for p in items:
            if not current:
                current = [p]
                cur_start, cur_end = p.start, p.end
                continue
            if p.start <= cur_end + stitch_window:
                current.append(p)
                cur_end = max(cur_end, p.end)
            else:
                emit()
                current = [p]
                cur_start, cur_end = p.start, p.end
        emit()
    clusters.sort(key=lambda r: r.seed_source_index)
    return clusters


def remove_promoter_peaks(
    peaks: Sequence[PeakRegion],
    annotation: Annotation,
    tss_window: int,
) -> Tuple[List[PeakRegion], int]:
    """Drop peaks fully contained in any TSS +/- tss_window interval."""
    if tss_window <= 0:
        return list(peaks)
    kept: List[PeakRegion] = []
    removed = 0
    for p in peaks:
        # A TSS window [pos-w, pos+w] contains [start,end] iff
        # end-w <= pos <= start+w.
        hits = annotation.tss_in_range(p.chrom, p.end - tss_window, p.start + tss_window)
        contained = False
        for t in hits:
            if p.strand != "." and t.strand != "." and p.strand != t.strand:
                continue
            if t.pos - tss_window <= p.start and p.end <= t.pos + tss_window:
                contained = True
                break
        if contained:
            removed += 1
        else:
            kept.append(p)
    return kept, removed


def fix_multi_tss_regions(
    clusters: Sequence[StitchedRegion],
    annotation: Annotation,
    allowed_gene_count: int = 2,
) -> Tuple[List[StitchedRegion], int]:
    """Reproduce ROSE's rule for stitched regions that span many TSSs.

    The upstream code replaces a stitched region by its original constituent
    loci when it overlaps more than two distinct gene symbols (``> 2``).
    """
    fixed: List[StitchedRegion] = []
    replaced = 0
    for r in clusters:
        hits = annotation.tss_in_range(r.chrom, r.start - 50, r.end + 50)
        names: List[str] = []
        seen: Set[str] = set()
        for t in hits:
            if r.strand != "." and t.strand != "." and r.strand != t.strand:
                continue
            g = t.gene_name
            if g not in seen:
                seen.add(g)
                names.append(g)
        if len(names) > allowed_gene_count and r.constituents:
            replaced += 1
            for c in r.constituents:
                fixed.append(
                    StitchedRegion(
                        id=c.id,
                        chrom=c.chrom,
                        start=c.start,
                        end=c.end,
                        strand=c.strand,
                        count=1,
                        seed_source_index=c.source_index,
                        constituents=[c],
                        from_stitching=False,
                    )
                )
        else:
            fixed.append(r)
    # LocusCollection de-duplicates identical loci.
    dedup: List[StitchedRegion] = []
    seen_keys: Set[Tuple[str, int, int, str]] = set()
    for r in fixed:
        key = (r.chrom, r.start, r.end, r.strand)
        if key in seen_keys:
            continue
        seen_keys.add(key)
        dedup.append(r)
    return dedup, replaced


def drop_y_regions(regions: Sequence[StitchedRegion]) -> Tuple[List[StitchedRegion], int]:
    kept = [r for r in regions if r.chrom != "Y"]
    return kept, len(regions) - len(kept)


def compute_constituent_sizes(
    regions: Sequence[StitchedRegion],
    original_peaks: Sequence[PeakRegion],
) -> List[int]:
    """Sum lengths of original peaks overlapping each final region.

    ROSE computes CONSTITUENT_SIZE from ``referenceCollection``, which is the
    original input (before TSS filtering).  We therefore use the original peak
    list, not only the constituents that survived TSS removal.
    """
    peak_bin = 1_000_000
    bins: Dict[str, Dict[int, List[PeakRegion]]] = defaultdict(lambda: defaultdict(list))
    for p in original_peaks:
        lo = max(0, p.start) // peak_bin
        hi = max(lo, p.end) // peak_bin
        for b in range(lo, hi + 1):
            bins[p.chrom][b].append(p)
    out: List[int] = []
    for r in regions:
        lo = max(0, r.start) // peak_bin
        hi = max(lo, r.end) // peak_bin
        total = 0
        seen: Set[int] = set()
        for b in range(lo, hi + 1):
            for p in bins.get(r.chrom, {}).get(b, ()):
                if id(p) in seen:
                    continue
                if p.start <= r.end and p.end >= r.start:
                    if r.strand != "." and p.strand != "." and r.strand != p.strand:
                        continue
                    seen.add(id(p))
                    total += p.length
        out.append(total)
    return out
