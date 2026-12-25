# ROSE2 review and what ASTRA adopted

Reference: <https://github.com/crazyhottommy/ROSE2> (reviewed December 2026).

ROSE2 is a useful modernization of ROSE: Python 3 packaging, a unified CLI,
argument parsing, logging, type hints, tests and a few performance/memory
changes. ASTRA already had most of those features, but ROSE2 is a good checklist
for a modern research tool.

## Adopted from ROSE2 / ROSE2-inspired

- **Packaging/CLI polish**: ASTRA already has a `pyproject.toml`, installable
  console command, `--version`, logging and a test suite. We added `astra main`
  as an alias for `astra run` to match the ROSE2/ROSE command convention.
- **BAM header checks**: both tools should inspect the SAM header rather than
  infer chromosome style from the first record. ASTRA uses pysam's header and
  index statistics.
- **Streaming I/O**: ASTRA already streams peak/GTF/table files and writes output
  incrementally.
- **Memory-conscious coverage**: ROSE2 highlights that coverage should not be
  stored as a per-base Python hash. ASTRA now uses a compact `array('i')`
  int32 difference/coverage buffer where safe (BAMs with fewer than 2 billion
  mapped reads), with an `int64` fallback. Region sums are accumulated in
  `int64`, and ASTRA no longer stores a second full-length prefix array. This
  halves the typical per-worker chromosome memory while preserving exact
  coverage sums. `array('i')` scalar updates were also faster than NumPy int32
  scalar updates in benchmarking, so the memory saving did not cost speed.

## Not adopted because it would change results

The user requirement is that ASTRA must not change the algorithm or output
numbers. These ROSE2 changes were therefore intentionally not copied:

1. **Gene-mapper shortcut** — ROSE2 skips the distal search when an
   overlapping/proximal gene exists and uses graduated 500 kb / 2 Mb / 10 Mb
   searches instead of the original ±50 Mb search. That can change which gene is
   reported as `CLOSEST_GENE` (and is not equivalent to ROSE's gene-mapping
   rules). ASTRA keeps the ROSE-compatible gene mapping, but implements it with
   indexed queries so it remains fast without changing the result.
2. **Interval coverage in `rose_bamToGFF.py`** — in the reviewed ROSE2 code, the
   interval-coverage branch does not apply the `floor` argument (ROSE_main uses
   `floor=1`) and still performs one `samtools view` per region. Adopting it
   would change the density calculation and lose ASTRA's streaming speed
   advantage. ASTRA instead keeps the exact ROSE floor/search semantics and uses
   a whole-chromosome NumPy pass.
3. **No-chr mappedGFF naming** — the reviewed ROSE2 no-chr branch still adds a
   `chr` prefix to mapped-GFF loci while the region table can remain no-chr.
   ASTRA's token-based chromosome harmonisation avoids this class of bug.
4. **Alternative cutoff description** — ROSE2's technical notes describe a
   cumulative-signal/linear-regression inflection rule, which is not the ROSE
   `optimize()`/`numPts_below_line()` rule used by `ROSE_callSuper.R` in the
   repository. ASTRA ports the actual ROSE cutoff, because changing it would
   change super-enhancer calls.

## Practical comparison

Against ROSE2, ASTRA is faster because it does not launch `samtools` per
stitched/original region; it streams each BAM/chromosome once and parallelizes
BAM × chromosome tasks. ROSE2 is useful as a lightweight packaging reference
and for its memory-awareness discussion, but its result-changing shortcuts are
deliberately excluded from ASTRA. ASTRA does not claim to be the fastest
implementation; the calibrated mode instead fits a Bayesian two-segment
rank-curve change-point model and reports a posterior cutoff interval and local
FDR, while the default remains exact ROSE.

See [`BENCHMARK.md`](BENCHMARK.md) for the rationale and evaluation plan.

The original ROSE limitations ASTRA fixes are listed in
[`WHY_ASTRA.md`](WHY_ASTRA.md).
