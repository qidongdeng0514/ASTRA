# Changelog

## 0.4.0

- Add `--mode calibrated`: control-aware Bayesian two-segment rank-curve model
  producing a posterior cutoff, 90% credible interval, posterior probability,
  local FDR, and calibrated super-element calls.
- Add `--fdr-threshold` (default 0.05).
- Add mark-agnostic `--element-type` and `--mark` metadata, with documented
  H3K27me3 interface for future super-element work. The validated benchmark
  remains super-enhancer-only.
- Keep exact ROSE behavior as the default; all calibrated results are additive
  and written to `<input>_Calibrated.table.txt`.
- Document calibration model, limitations, and ATAC-seq guidance in
  `docs/CALIBRATION.md`.

## 0.3.1

- Reduce quantification memory and runtime: use an `array('i')` int32
  difference/coverage buffer for BAMs below 2 billion mapped reads, keep int64
  fallback, and accumulate region sums in int64 without a second full-length
  prefix array. Validation: human 77.1 s -> 73.5 s, bovine no-MT 26.4 s -> 22.7 s.
- Add `astra main` as a ROSE2-compatible alias for `astra run`.
- Document the ROSE2 comparison and which optimizations were intentionally not
  adopted because they would change results.

## 0.3.0

- Rename the tool/algorithm to **ASTRA** (Algorithm for Super-Regulatory
  Elements Through Rank-based Assignment).
- Package/module renamed from `rose_ng` to `astra`; primary command is now
  `astra`.
- Keep the legacy `rose-ng` command and `ROSE_NG_ANNOTATIONS` environment
  variable as compatibility aliases.
- New run manifests/logs are `<input>.astra.json` / `<input>.astra.log`.

## 0.2.2

- Fix the hockey-stick plot orientation: signals are now sorted weak-to-strong
  on the x-axis, matching `ROSE_callSuper.R`. Tables keep ROSE's rank order
  (strongest first).

## 0.2.1

- Add `--exclude-chroms` (e.g. `MT`/`chrM`) to drop chromosomes before
  stitching.
- Warn when a mitochondrial region dominates the signal distribution and
  inflates ROSE's max-based cutoff.
- Document the bovine CUT&RUN MT-outlier effect: 74 super-enhancers with MT vs
  915 with MT excluded.

## 0.2.0

- Built-in species/reference metadata for pig, cow, sheep and rat.
- Native Ensembl GTF parsing (`--annotation-format gtf`) and GTF-to-UCSC
  annotation conversion.
- `scripts/prepare_reference.py` for building reference bundles
  (download/filter/index/convert) and recording provenance in manifests.
- Genome aliases (`pig`/`porcine`/`Sus_scrofa`/`Sscrofa11.1`,
  `cow`/`bovine`/`ARS-UCD2.0`, `sheep`/`ovine`/`ARS-UI_Ramb_v3.0`,
  `rat`/`GRCr8`).
- Server annotations for pig/cow/rat/sheep and validated bovine run; fixes the
  original no-chr mapped-GFF mismatch and the negative-search-start bug near
  chromosome starts.

## 0.1.0

Initial release.

- Automatic chromosome-name harmonisation across BAM, peaks and annotation.
- Fast streaming BAM quantification with original-ROSE search-window semantics.
- Python port of ROSE's R/Brent cutoff calculation.
- Indexed gene mapping reproducing ROSE's output ordering and gene-ID choices.
- BED3/BED6/GFF peak support, validation, logging and JSON manifest.
- `check` and `run` commands; optional parallel BAM/chromosome quantification.
- Test suite and CI workflow.
