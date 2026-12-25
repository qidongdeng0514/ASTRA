# Why ASTRA? Limitations of the original ROSE

ASTRA keeps the statistical definitions and output conventions of ROSE, but
addresses a number of practical and scientific limitations in the original
implementation. This list is based on using both tools on the same datasets.

## Input and chromosome naming

- **Hard-coded `chr` expectation.** Original ROSE documentation requires BAM
  contigs to start with `chr`. Its no-chr code path also has a bug: it writes
  `chr`-prefixed mapped-GFF coordinates but leaves the stitched region table
  without `chr`, so the final matching step produces zero signals for every
  region. ASTRA harmonises BAM, peaks and annotation through a common chromosome
  token and never rewrites BAMs.
- **Inconsistent chrY handling.** Original ROSE removes exactly `chrY`, so a
  no-chr `Y` is not dropped. ASTRA handles `chrY` and `Y` consistently.
- **Mitochondrial signal is not handled.** In CUT&RUN/H3K4me3 data, an extreme
  MT region can dominate the max-based cutoff and suppress the number of
  called super-enhancers (in the bovine validation: 74 with MT vs 915 with MT
  excluded). ASTRA warns about this and offers `--exclude-chroms MT`.
- **No input validation.** BED3/BED4, headers, comments, duplicate loci, invalid
  intervals, unknown contigs and out-of-bounds coordinates can fail late or
  silently. ASTRA validates these before running.
- **BAM/index checks are weak.** The original only looks for a `.bai` filename
  and does not compare contig lengths or naming between BAMs. ASTRA checks
  indexed BAMs, contig-length agreement and per-BAM contig aliases.

## Performance and scalability

- **One `samtools view` subprocess per region.** `ROSE_bamToGFF.py` is invoked
  for every stitched region and again for every original constituent region.
  On ~46,000 peaks / ~16,000 stitched regions this dominates runtime. ASTRA
  streams each BAM/chromosome once.
- **Slow gene mapping.** The original gene mapper uses LocusCollection queries
  and a ±50 Mb distal search per enhancer; the AllStitched step took roughly two
  hours on the validation dataset. ASTRA uses indexed transcript/TSS queries.
- **Background shell orchestration.** `ROSE_main.py` launches background
  `os.system` jobs, sleeps for fixed periods and polls for output up to 12
  hours. It does not reliably propagate process failures. ASTRA uses managed
  processes and checks exit status.
- **No parallelism control.** ASTRA quantifies BAM/chromosome tasks in parallel
  with configurable `--threads`.

## Robustness, reproducibility and outputs

- **No real log or manifest.** Original ROSE prints to stdout/stderr and writes
  R warnings; there is no machine-readable record of parameters, input paths,
  checksums or software versions. ASTRA writes `<input>.astra.log` and
  `<input>.astra.json`.
- **Unsafe output directory handling.** Running again can mix stale and new
  outputs. ASTRA refuses a non-empty output directory unless `--force` is given.
- **Silent/partial failures.** R warnings, failed mapping jobs, missing
  annotation files and R errors are easy to miss. ASTRA fails with actionable
  messages and writes warnings to the manifest.
- **Hard-coded paths and genome list.** Original ROSE expects annotation files
  under a relative `annotation/` directory and only knows a fixed set of
  genome keys (mm39 is not included in the classic genome dictionary). ASTRA
  searches explicit paths/environment variables and has species metadata for
  pig, cow, sheep and rat.
- **R dependency and quirks.** The cutoff and plot require R and depend on R's
  `optimize()` behaviour. ASTRA ports the Brent search to Python and preserves
  the ROSE result, removing the R runtime requirement.

## Gene models and species support

- **RefSeq/UCSC only.** Original ROSE accepts UCSC refGene-style tables only.
  Ensembl GTFs, standard for pig/cow/sheep/rat, are not supported. ASTRA reads
  UCSC tables or Ensembl GTF directly and can convert GTF to a ROSE-compatible
  table.
- **Hidden RefSeq default.** `ROSE_main.py` calls the gene mapper with
  `-r TRUE`, so `REGION_TO_GENE` uses transcript IDs even if the user intended
  symbols. ASTRA defaults to the same behaviour for compatibility but exposes
  `--gene-id symbol`.
- **Gene-mapping details are opaque.** Duplicate symbols, transcript ordering
  and nearest-gene ties follow legacy collection behaviour. ASTRA documents
  and implements these rules explicitly.

## Statistical/algorithmic choices that remain

These are intentional compatibility choices rather than bugs fixed in ASTRA:

- **ROSE cutoff remains max-sensitive.** The default cutoff is still the ROSE
  hockey-stick rule `slope=(max-min)/n`. ASTRA warns about a dominant MT region
  but does not silently change the default statistical definition. The optional
  `--mode calibrated` provides a separate Bayesian rank-curve change-point
  summary with a posterior cutoff credible interval and local-FDR calls; it is
  additive and does not replace the ROSE-compatible default.
- **`--floor 1` and 200-bp extension are historical defaults.** They are now
  configurable, but remain the defaults so results match ROSE.
- **Original read-counting semantics are preserved.** Secondary/supplementary
  alignments are included, CIGAR-N reads are skipped, and the pseudo-end uses
  sequence length rather than reference span. MAPQ, duplicate, blacklist,
  fragment-length and library-specific filtering are not built in; pre-filter
  the BAM if those are required.
- **TSS rules are inherited.** The upstream `>2 distinct gene symbols` rule,
  50-kb proximal window and 50-Mb distal search are retained for compatibility.

## Remaining limitations of ASTRA itself

- BAM only (no CRAM), coordinate-sorted and indexed.
- Annotation must be transcript-level UCSC refGene-style or Ensembl GTF; GFF3
  gene annotations are not supported.
- A matched input/IgG BAM is optional, not required. Without one, there is no
  background subtraction.
- The default cutoff is still ROSE's max-based rule; use `--exclude-chroms MT`
  (and consider pre-filtering other outliers) for CUT&RUN. The optional
  calibrated mode gives a model-based alternative but is not a substitute for
  the ROSE-compatible default.
- Quantification memory scales with chromosome length per worker
  (approximately 4 bytes per base for normal BAMs, 8 bytes above 2 billion
  mapped reads); choose `--threads` accordingly.
- ASTRA calls super-enhancers per sample. Differential/statistical comparison
  across conditions is outside its scope.
