# Benchmark strategy: super-regulatory elements have no single gold standard

## The conceptual issue

A super-enhancer is not a molecular entity with a unique binary ground truth.
In ROSE-style methods it is an **operational label** for a cluster of enhancer
peaks whose rank signal exceeds an algorithmically chosen cutoff. The result
depends on:

- the histone mark or other signal (H3K27ac, H3K4me3, BRD4, MED1, ...);
- the peak caller and peak thresholds;
- the stitching distance and TSS exclusion;
- read extension, floor, input subtraction and RPM normalisation;
- the cutoff rule.

Different combinations produce different "super-enhancer" sets. There is no
universal gold-standard list. This is also true for the newer super-silencer
literature, where H3K27me3-rich regions and silencer-component clusters are
operational definitions rather than a single biological truth.

Therefore a benchmark should not pretend to measure "accuracy against the true
super-enhancers." It should measure:

1. **Construct validity**: does the method implement its stated operational
   definition reproducibly?
2. **Agreement with the operational standard**: does it reproduce ROSE/ROSE2
   calls, ranks and gene assignments where expected?
3. **Stability**: are calls/cutoffs stable under read resampling, downsampling,
   parameter changes and outliers?
4. **External biological validity**: are calls enriched for known SE target
   genes, cell-identity genes, expression changes, CRISPR perturbations or
   orthogonal marks?
5. **Calibration**: does the claimed local FDR/confidence behave as stated on
   simulations and negative controls?

"No gold standard" does not mean "no comparison." It means the comparison must
be framed as relative performance and construct validity, not as a claim of
absolute truth.

## Comparison set

### Primary comparisons

- **ROSE** (published, Whyte et al. 2013; Lovén et al. 2013): the direct
  predecessor and the operational definition ASTRA's default mode reproduces.
- **ROSE2** (maintained Python implementation): useful as an implementation
  baseline and for ROSE-compatible output comparisons. Check its publication
  status before describing it as a peer-reviewed method.
- **One independent published SE caller**, for example HOMER's super-enhancer
  mode or LILY (copy-number-aware ROSE-like calling for cancer), where the
  corresponding biological context is relevant.

ASTRA's differentiation is not raw speed and not feature count. It is the
calibrated, control-aware rank-curve model that reports a posterior cutoff
interval and local FDR while retaining exact ROSE compatibility.

## Minimum evaluation package

### 1. Reproducibility / compatibility

- Reproduce ROSE's default tables exactly (already validated on GSE172116:
  16,322 regions, cutoff 7471.4020, 1,150 SEs).
- Show that `--mode calibrated` does not alter ROSE-mode files.

### 2. Calibration and simulations

- Simulated rank curves with known breakpoints: posterior cutoff bias,
  credible-interval coverage, local-FDR calibration.
- Real data: downsampling, outlier injection (e.g. MT), and control/no-control
  contrasts.
- Negative controls: shuffled signal, control-only, random labels.

### 3. Real-data benchmarks

- ENCODE/Roadmap H3K27ac with matched input and replicates.
- Known SE target genes (MYC, BCL2, cell-identity genes).
- SEdb/dbSUPER and independent expression/CRISPR evidence.
- H3K27me3 super-silencer benchmark: GM12878 H3K27me3 (ENCSR000DRX) with
  control (ENCSR000DRV); K562 H3K27me3 (ENCSR000AKQ) with control
  (ENCSR000AKY). Use the published GM12878 silencer/SS reference from Huang et
  al. 2025 (879 SS, 4,617 constituent silencers) as an operational reference.
- Multi-species data as an application, not as the sole benchmark.
- Never use one database as both training and the only validation set.

### 4. Reporting

Report runtime, memory, SE counts, overlap, rank correlation, cutoff/CI,
local-FDR calibration, and negative results. Provide commands, versions and
seeds. A method that is "different" but not compared to any baseline is not
enough for a Bioinformatics methods paper.

## Paper positioning

Avoid the claim "ASTRA finds the true super-enhancers." Instead:

> ASTRA preserves the field-standard ROSE operational definition and adds a
> calibrated rank-curve model that quantifies cutoff uncertainty and local FDR,
> while remaining usable for other super-regulatory elements through the same
> mark-agnostic engine.

This makes the lack of a gold standard part of the motivation, not a weakness
that is hidden.
