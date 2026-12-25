# Calibrated mode: Bayesian rank-curve local FDR

The default `astra` mode is an exact ROSE-compatible caller. Calibrated mode is
an optional, additive analysis for super-enhancer (and future super-element)
calls. It does not replace the ROSE cutoff or alter the standard ROSE tables.

## Motivation

ROSE's cutoff is a deterministic geometric tangent on the sorted signal curve.
It has no accompanying uncertainty and is influenced by extremes in the signal
distribution. Bootstrap/downsampling stability measures resampling stability,
rather than a model-based posterior probability that a region belongs to the
super-enhancer tail.

ASTRA's calibrated mode models the rank curve itself and returns:

- posterior median cutoff;
- 90% credible interval for the cutoff;
- posterior probability that each region is in the super tail;
- local false-discovery rate (local FDR);
- calibrated calls at a user-selected local-FDR threshold.

## Model

Let `s_1 >= s_2 >= ... >= s_n` be the descending ROSE-compatible rank signal
(control-subtracted when a control BAM is supplied). The model is

```text
s_r = a1 + b1 * r + error,   r <= k
s_r = a2 + b2 * r + error,   r > k
```

where `k` is an unknown breakpoint, the two segments are ordinary linear
regressions, and `error ~ N(0, sigma^2)` with unknown `sigma`. For each
admissible `k` the two segments are fitted by least squares. The profile
likelihood is `SSE(k)^(-n/2)`; a uniform prior over admissible breakpoints gives
the posterior `P(k | data)`.

For a region of rank `r`:

```text
P(super | data) = P(k >= r | data)
local_fdr       = 1 - P(super | data)
```

The calibrated set is `local_fdr <= --fdr-threshold`. The reported cutoff is the
posterior median; its 90% credible interval is the 5th–95th percentile of the
posterior breakpoint cutoffs.

The model is fitted at the region level, so it adds little runtime after BAM
quantification.

## Why not a control-only empirical FDR?

We tested input/control-based empirical-null formulations. A control BAM is a
negative control for **background vs enrichment**, not for **typical enhancer vs
super-enhancer**. In H3K4me3/H3K27ac data most true enhancers are strongly
enriched over input; a control-based enrichment test labels nearly all regions
as significant and cannot identify the super-enhancer tail. A reverse-contrast
or sign-flip null similarly conflates "not enriched" with "not super".

The rank-curve change-point model instead models the transition from the
super-enhancer tail to the typical-enhancer body. The control BAM is still used
to build the control-subtracted rank signal, which is the standard ROSE signal.

## H3K27me3 and other super elements

The model is mark-agnostic. To apply it to H3K27me3-defined super-silencers, use
the same engine with H3K27me3 peaks/BAM and mark metadata:

```bash
astra run -g hg38 \
  -i silencer_components.bed \
  -r H3K27me3.bam -c Input.bam \
  --mode calibrated --fdr-threshold 0.05 \
  --element-type silencer --mark H3K27me3 \
  -o results/SS
```

The H3K27me3 interface uses the same calibration engine.

## Limitations

- The two-segment linear model is an approximation to the empirical rank curve.
- Extreme outliers (e.g. a mitochondrial region) can still influence the fit;
  use `--exclude-chroms MT` or inspect the calibrated summary.
- The model is currently validated on super-enhancers; other super-element
  types need dedicated benchmarks.
- Local FDR is a posterior probability under this model, not a distribution-free
  frequentist guarantee.
