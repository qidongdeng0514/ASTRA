"""Fast ROSE-style read-density quantification.

The original ROSE_bamToGFF invokes ``samtools view`` once per region.
Here each BAM/chromosome is streamed once with pysam and a difference array
is used to build exactly the same read-extension coverage, then the same
per-region sum is extracted.  The mathematical definition follows ROSE:

* every mapped alignment (including secondary/supplementary, as in
  ``samtools view``) is considered;
* alignments with ``N`` in the CIGAR are skipped;
* each read is extended 200 bp in its 3' direction (configurable);
* base coverage over the region interior (``start < x < end``) is summed,
  after dropping bases with coverage <= floor (ROSE_main uses floor=1);
* density = sum / (end-start) / (mapped/1e6), rounded to 4 decimals;
* signal = density * (end-start).
"""

from __future__ import annotations

from array import array
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
import bisect
import logging
from typing import Dict, List, Sequence, Set, Tuple

import numpy as np

from .genome import Naming
from .regions import StitchedRegion


class QuantifyError(RuntimeError):
    pass


# A per-base coverage count cannot exceed the number of mapped alignments.
# int32 is safe up to ~2.1 billion reads; fall back to int64 for larger BAMs.
INT32_SAFE_LIMIT = 2_000_000_000


def coverage_dtype(mapped: int):
    import numpy as np

    return np.int64 if int(mapped) >= INT32_SAFE_LIMIT else np.int32


@dataclass
class QuantResult:
    coverage_sums: List[List[int]]  # [bam_index][region_index]
    signals: List[List[float]]      # [bam_index][region_index]
    mmr: List[float]


def _recompute_region(aln, aliases, start, end, extension, floor):
    """Exact original-ROSE coverage for one region.

    The original bamToGFF fetches reads overlapping the *alignment* interval
    ``[start-extension, end+extension]`` (samtools view).  A genome-wide
    difference array can include an extra read when soft clips/insertions make
    the sequence length longer than the reference span; those reads are rare
    and are handled by recomputing only the affected regions with this
    original inclusion rule.
    """
    size = end - start + 2
    diff = np.zeros(size, dtype=np.int64)
    for contig in aliases:
        contig_len = aln.get_reference_length(contig)
        fetch_start = max(0, start - extension - 1)  # 0-based, half-open
        fetch_end = min(end + extension, contig_len)
        if fetch_start >= fetch_end:
            continue
        for rec in aln.fetch(contig, fetch_start, fetch_end):
            if rec.is_unmapped:
                continue
            ct = rec.cigartuples
            if ct:
                skip = False
                for op, _ln in ct:
                    if op == 3:
                        skip = True
                        break
                if skip:
                    continue
            qlen = rec.query_length
            if not qlen:
                seq = rec.query_sequence
                qlen = len(seq) if seq is not None else 1
            pos1 = rec.reference_start + 1
            if rec.is_reverse:
                rs = pos1 - extension
                re_ = pos1 + qlen
            else:
                rs = pos1
                re_ = pos1 + qlen + extension
            a = max(rs, start)
            b = min(re_, end)
            if a <= b:
                diff[a - start] += 1
                diff[b - start + 1] -= 1
    np.cumsum(diff, out=diff)
    if end - start - 1 <= 0:
        return 0
    interior = diff[1 : end - start]
    if floor > 0:
        interior = interior[interior > floor]
    return int(interior.sum())


def _coverage_task(args):
    """Worker: return per-region coverage sums for one BAM/chromosome."""
    bam_path, aliases, chrom_len, regions, extension, floor, mapped = args
    import pysam  # imported in the worker to keep spawn/pickle imports small

    # Region-start lookup used to spot the rare reads described in
    # _recompute_region.  Only region starts matter for the inclusion test.
    start_map: Dict[int, List[int]] = {}
    region_by_index: Dict[int, Tuple[int, int]] = {}
    for idx, start, end in regions:
        start_map.setdefault(start, []).append(idx)
        region_by_index[idx] = (start, end)
    starts_sorted = sorted(start_map)
    min_start = starts_sorted[0] if starts_sorted else 0
    max_start = starts_sorted[-1] if starts_sorted else -1
    candidates: Set[int] = set()

    with pysam.AlignmentFile(bam_path, "rb") as aln:
        # Memory optimization: an array('i') holds int32 difference/coverage
        # values in 4 bytes/base. Python-array scalar updates are faster than
        # NumPy int32 scalar updates (a common surprise), and np.frombuffer
        # shares the same 4-byte buffer for the vectorized cumsum below.
        # Very large BAMs (>2 billion mapped reads) fall back to int64.
        use_int32 = coverage_dtype(mapped) is np.int32 and array("i").itemsize == 4
        if use_int32:
            events = array("i", [0]) * (chrom_len + 2)
        else:
            events = np.zeros(chrom_len + 2, dtype=np.int64)
        for contig in aliases:
            for rec in aln.fetch(contig):
                if rec.is_unmapped:
                    continue
                ct = rec.cigartuples
                ref_span = 0
                if ct:
                    skip = False
                    for op, ln in ct:
                        if op == 3:  # CIGAR N (spliced)
                            skip = True
                            break
                        if op in (0, 2, 7, 8):  # M, D, =, X
                            ref_span += ln
                    if skip:
                        continue
                qlen = rec.query_length
                if not qlen:
                    seq = rec.query_sequence
                    qlen = len(seq) if seq is not None else 1
                pos1 = rec.reference_start + 1  # original ROSE uses SAM POS
                extra = qlen - ref_span
                if extra > 0 and starts_sorted:
                    alignment_end = pos1 + ref_span - 1
                    if rec.is_reverse:
                        # Reverse reads left of the search window can only
                        # reach it when extra > extension.
                        low = alignment_end + extension + 1
                        high = alignment_end + extra
                    else:
                        low = alignment_end + extension + 1
                        high = alignment_end + extra + extension
                    if high >= min_start and low <= max_start:
                        low = max(low, min_start)
                        high = min(high, max_start)
                        if high - low <= 8:
                            for s in range(low, high + 1):
                                idxs = start_map.get(s)
                                if idxs:
                                    candidates.update(idxs)
                        else:
                            left = bisect.bisect_left(starts_sorted, low)
                            right = bisect.bisect_right(starts_sorted, high)
                            for s in starts_sorted[left:right]:
                                candidates.update(start_map[s])
                if rec.is_reverse:
                    rs = pos1 - extension
                    re_ = pos1 + qlen
                else:
                    rs = pos1
                    re_ = pos1 + qlen + extension
                if rs < 1:
                    rs = 1
                if re_ > chrom_len:
                    re_ = chrom_len
                if rs <= re_:
                    events[rs] += 1
                    events[re_ + 1] -= 1

        # coverage per base (indices are 1-based coordinates)
        if use_int32:
            coverage = np.frombuffer(events, dtype=np.int32)
        else:
            coverage = events
        np.cumsum(coverage, dtype=coverage.dtype, out=coverage)
        if floor > 0:
            coverage[coverage <= floor] = 0
        # Sum each region's retained coverage directly, using int64 accumulation.
        # This avoids a second (large) int64 prefix array.
        out: List[Tuple[int, int]] = []
        for idx, start, end in regions:
            if end - start - 1 > 0:
                out.append((idx, int(coverage[start + 1 : end].sum(dtype=np.int64))))
            else:
                out.append((idx, 0))

        # Recompute regions that may have included a read not overlapping the
        # original search window (soft clips / insertions).
        if candidates:
            fixed = {
                idx: _recompute_region(
                    aln, aliases, region_by_index[idx][0], region_by_index[idx][1],
                    extension, floor,
                )
                for idx in candidates
            }
            out = [(idx, fixed.get(idx, value)) for idx, value in out]
    return out


def _mmr(mapped: int, no_rpm: bool) -> float:
    if no_rpm:
        return 1.0
    mmr = round(float(mapped) / 1_000_000.0, 4)
    if mmr == 0.0:
        # Original ROSE would divide by zero for extremely small BAMs.
        return float(mapped) / 1_000_000.0
    return mmr


def quantify_bams(
    naming: Naming,
    bam_paths: Sequence[str],
    regions: Sequence[StitchedRegion],
    extension: int = 200,
    floor: int = 1,
    no_rpm: bool = False,
    threads: int = 1,
    logger: logging.Logger | None = None,
) -> QuantResult:
    log = logger or logging.getLogger(__name__)
    if extension < 0:
        raise QuantifyError("--extension must be >= 0")
    if floor < 0:
        raise QuantifyError("--floor must be >= 0")
    if len(bam_paths) != len(naming.bams):
        raise QuantifyError("BAM metadata does not match BAM paths")

    n_bams = len(bam_paths)
    n_regions = len(regions)
    if n_regions == 0:
        raise QuantifyError("No stitched regions to quantify")

    by_token: Dict[str, List[Tuple[int, int, int]]] = {}
    for i, r in enumerate(regions):
        by_token.setdefault(r.chrom, []).append((i, r.start, r.end))

    tasks = []
    task_meta = []
    for bi, bam in enumerate(naming.bams):
        for token, regs in by_token.items():
            aliases = naming.aliases_for(bi, token)
            if not aliases:
                continue
            task = (
                bam_paths[bi],
                aliases,
                naming.lengths[token],
                regs,
                extension,
                floor,
                bam.mapped,
            )
            tasks.append(task)
            task_meta.append((bi, token, len(regs)))

    sums: List[List[int]] = [[0] * n_regions for _ in range(n_bams)]

    def record(bi: int, token: str, vals: List[Tuple[int, int]]) -> None:
        for idx, value in vals:
            sums[bi][idx] = value

    if threads > 1 and len(tasks) > 1:
        workers = min(int(threads), len(tasks))
        log.info("Quantifying %d BAM/chromosome task(s) with %d workers", len(tasks), workers)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(_coverage_task, t): m for t, m in zip(tasks, task_meta)}
            done = 0
            for fut in as_completed(futures):
                bi, token, n = futures[fut]
                vals = fut.result()
                record(bi, token, vals)
                done += 1
                if done % 20 == 0 or done == len(tasks):
                    log.info("  quantified %d/%d tasks", done, len(tasks))
    else:
        for task, (bi, token, n) in zip(tasks, task_meta):
            log.info(
                "  quantifying %s on %s (%d region%s)",
                naming.bams[bi].name,
                naming.display_for(token),
                n,
                "" if n == 1 else "s",
            )
            record(bi, token, _coverage_task(task))

    mmrs = [_mmr(b.mapped, no_rpm) for b in naming.bams]
    signals: List[List[float]] = []
    for bi in range(n_bams):
        mmr = mmrs[bi]
        vals: List[float] = []
        for ri, r in enumerate(regions):
            bin_size = r.end - r.start
            total = sums[bi][ri]
            if bin_size <= 0:
                vals.append(0.0)
                continue
            density = round(float(total) / float(bin_size) / mmr, 4)
            # Keep the unrounded product.  ROSE's R scripts rank on these
            # full-precision values; R's write.table displays 15 significant
            # digits (usually four decimals here).
            vals.append(density * bin_size)
        signals.append(vals)
    return QuantResult(coverage_sums=sums, signals=signals, mmr=mmrs)
