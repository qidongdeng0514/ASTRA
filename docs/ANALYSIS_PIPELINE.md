# Analysis pipeline for the ASTRA Bioinformatics Original Paper

This is the locked first-submission plan for an **Original Paper**, not an
Application Note. The paper has two benchmarks of the same mark-agnostic
algorithm:

1. **Super-enhancers** from H3K27ac / H3K4me3.
2. **Super-silencers** from H3K27me3.

The algorithm is unchanged between them: ROSE-compatible rank signal +
Bayesian two-segment rank-curve change-point model + control-aware local FDR.

The default `--mode rose` remains an exact ROSE-compatible output. The
calibrated mode is additive and writes a separate table. No claim is made that
any SE/SS caller is a universal gold standard.

## 1. Article type and positioning

- Target: Bioinformatics **Original Paper**.
  - Up to 7 pages, approximately 5,000 words excluding figures.
  - Actual biological data are required; simulation is supplementary.
  - Title includes the software name.
- Main claim:

> ASTRA provides a calibrated, control-aware rank-based assignment framework
> for super-enhancers and super-silencers, while preserving exact ROSE
> compatibility.

- Do not claim a universal biological definition of an SE/SS.
- Do not claim bivalent or other super-element classes in this paper.

## 2. Core algorithm

For a descending rank signal `s_1 >= ... >= s_n`:

```text
s_r = a1 + b1*r + error,  r <= k
s_r = a2 + b2*r + error,  r > k
```

The breakpoint `k` has a posterior distribution; a region of rank `r` has
`P(super) = P(k >= r)` and `local_fdr = 1 - P(super)`. The reported cutoff is
the posterior median, with a 90% credible interval. The model is fitted at the
region level after BAM quantification.

The control BAM is required for calibrated mode and is used to form the
control-subtracted ROSE rank signal. This is not an input-vs-treatment
enrichment test; the control calibrates background, while the rank-curve model
defines the super-element tail.

## 3. Data freeze for an Original Paper

### 3.1 Super-enhancer benchmark

- ENCODE/Roadmap H3K27ac ChIP-seq with matched input, preferably at least two
  independent cell types and biological replicates.
- The existing GSE172116 human H3K4me3 data (treatment + input) as a second
  context and for exact ROSE compatibility.
- For methods comparisons, use the same BAM, peaks, annotation and
  stitch/TSS/floor/extension settings across ROSE, ROSE2 and ASTRA.

### 3.2 Super-silencer benchmark

The primary public H3K27me3 data are available from ENCODE:

| Cell line | H3K27me3 experiment | Matched input | Replicates | Assembly |
|---|---|---|---|---|
| GM12878 | ENCSR000DRX | ENCSR000DRV | 2 | hg19/GRCh38 |
| K562 | ENCSR000AKQ | ENCSR000AKY | 3 input replicates | hg19/GRCh38 |

Additional public H3K27me3 resources:

- GSE163620: multi-species oocyte/early-embryo H3K27me3 and H3K4me3 with
  Smart-seq2 (human, bovine, porcine, rat, mouse). Use as a cross-species
  application; if a matched input is unavailable for a sample, use ROSE mode and
  state that limitation.
- GSE232298: 501mel H3K27me3 CUT&RUN; useful only if a matched control is
  available.

For GM12878, use the published silencer-component/SS resource from Huang et al.
2025 (Nature Communications): 34,605 silencers, 4,617 constituent silencers in
SS regions, and 879 SS calls. Treat these as a published **operational
reference**, not as a gold standard. Match the genome build to the published
coordinates (liftOver if necessary).

### 3.3 Functional/biological validation

Use independent evidence rather than circular comparison:

- known SE genes: MYC, BCL2, cell-identity genes;
- known SS loci: BACH2, BCL6 and published FGF18 examples;
- overlap with H3K27me3-rich regions (MRRs);
- published luciferase, CRISPR deletion, Hi-C/4C and RNA-seq evidence where
  available;
- cross-species early-embryo analysis, if the data pass quality control.

## 4. Commands

### 4.1 Super-enhancer mode

```bash
astra run -g hg38 \
  -i H3K27ac_peaks.bed \
  -r H3K27ac.bam -c H3K27ac_Input.bam \
  --mode calibrated --fdr-threshold 0.05 \
  --element-type enhancer --mark H3K27ac \
  --stitch 12500 --tss 0 --threads 8 \
  -o results/SE_calibrated
```

Exact ROSE-compatible run:

```bash
astra run -g hg38 \
  -i H3K27ac_peaks.bed \
  -r H3K27ac.bam -c H3K27ac_Input.bam \
  --mode rose --stitch 12500 --tss 0 --threads 8 \
  -o results/SE_rose
```

### 4.2 Super-silencer mode

```bash
astra run -g hg38 \
  -i GM12878_silencer_components.bed \
  -r H3K27me3.bam -c H3K27me3_Input.bam \
  --mode calibrated --fdr-threshold 0.05 \
  --element-type silencer --mark H3K27me3 \
  --stitch 12500 --tss 0 --threads 8 \
  -o results/SS_calibrated
```

Use the published silencer components as the constituent-element universe.
Do not use all H3K27me3 broad peaks as a substitute without explicitly
redefining the benchmark.

## 5. Benchmark matrix

### 5.1 Methods

- **ROSE** (published): direct predecessor and operational reference.
- **ROSE2** (widely used implementation): implementation baseline; verify its
  publication status before calling it a peer-reviewed method.
- **One independent published method**: HOMER super-enhancer mode for SE and,
  where applicable, LILY for copy-number-aware cancer contexts.

No unpublished implementation is used as a gold standard or as a required main
comparison.

### 5.2 Metrics

For both SE and SS:

- exact ROSE compatibility in `--mode rose`;
- number of peaks, stitched regions, and super elements;
- ROSE cutoff and calibrated posterior cutoff;
- 90% credible interval;
- local-FDR calibration and number of calls at multiple thresholds;
- overlap (Jaccard) and rank correlation with the published reference/calls;
- stability under read downsampling, outlier injection and replicate splits;
- runtime and peak memory;
- negative controls: shuffled signal, control-only and label permutation.

Super-enhancer-specific:

- known SE genes and SEdb/dbSUPER overlap;
- RNA-seq association;
- H3K27ac/H3K4me3 orthogonal evidence.

Super-silencer-specific:

- overlap with the published 879 GM12878 SS and 4,617 constituent silencers;
- overlap with H3K27me3-rich regions (MRRs);
- known BACH2/BCL6/FGF18 loci;
- H3K27me3 vs H3K27ac polarity;
- public functional evidence (luciferase, STARR-seq, CRISPR, Hi-C, RNA-seq);
- cross-species early-embryo behavior where input control permits.

## 6. Statistical validation

### Simulation

- Generate rank curves with known breakpoints.
- Inject extreme outliers, variable depth and noise.
- Measure posterior cutoff bias, credible-interval coverage, local-FDR
  calibration, and false-call rate.
- Compare the calibrated model to the ROSE tangent cutoff.

### Real data

- GSE172116 exact ROSE compatibility.
- ENCODE/Roadmap H3K27ac SE benchmark.
- ENCODE GM12878 and K562 H3K27me3 SS benchmark.
- GSE163620 cross-species application.
- Replicate/downsampling/outlier stability.

## 7. Figures for the Original Paper

1. **Method overview**: ROSE-compatible signal, Bayesian rank-curve model,
   posterior cutoff, local FDR, and SE/SS application.
2. **Calibration**: simulation breakpoint recovery, credible-interval coverage,
   local-FDR calibration and outlier/downsampling sensitivity.
3. **SE benchmark**: H3K27ac data, ROSE/ROSE2/HOMER comparison, known SE genes
   and stability.
4. **SS benchmark**: GM12878/K562 H3K27me3, published SS/MRR overlap, known
   BACH2/BCL6/FGF18 loci and functional evidence.
5. **Biological application**: cross-species early embryo SE/SS dynamics or
   another independent biological context.

## 8. Software release requirements

- stable GitHub URL;
- Zenodo DOI for the exact release;
- PyPI and Bioconda;
- Docker/Singularity;
- test data and expected outputs;
- CI;
- complete parameter documentation;
- license;
- commands and seeds for every figure.

## 9. Decision gates

Do not submit until:

- exact ROSE compatibility is reproduced on the primary dataset;
- the calibrated model passes simulation calibration and stability checks;
- SE and SS benchmarks have independent biological support;
- at least one published independent method is compared;
- the H3K27me3 SS benchmark is reproducible from public data;
- all software packaging and figure-generation commands are available;
- the paper does not overclaim a universal SE/SS definition.

## 10. Out of scope

- bivalent classification;
- other super-element classes;
- claims that any method provides a universal gold-standard SE/SS list.
