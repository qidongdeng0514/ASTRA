"""Bayesian rank-curve calibration for ROSE-style super-element calls.

ROSE chooses the super-element cutoff by a geometric tangent to the sorted
signal curve.  That cutoff is deterministic and has no associated uncertainty,
and it is sensitive to a single extreme region.  This module adds an optional
calibrated mode: the sorted signal curve is modelled as two contiguous linear
segments (super-element tail and typical-element body) with an unknown
breakpoint.  The posterior over the breakpoint gives

* a posterior median cutoff and a 90% credible interval,
* a posterior probability that each region belongs to the super tail,
* a local false-discovery rate (local FDR), and
* a calibrated set of calls at a user-specified local-FDR threshold.

The model is deliberately applied to the same ROSE-compatible rank signal
(control-subtracted when a control BAM is supplied), so the default ROSE mode
is unchanged and a control BAM is used to calibrate the signal rather than to
define a new signal scale.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np


class CalibrationError(RuntimeError):
    pass


@dataclass
class RankCalibration:
    method: str
    cutoff: float
    cutoff_low: float
    cutoff_high: float
    k_median: int
    k_mean: float
    k_low: int
    k_high: int
    n: int
    n_expected: float
    fdr_threshold: float
    prob_super: np.ndarray
    local_fdr: np.ndarray
    is_super_calibrated: np.ndarray
    order: np.ndarray


def _prefix(v: np.ndarray) -> np.ndarray:
    return np.concatenate(([0.0], np.cumsum(v, dtype=float)))


def fit_rank_change_point(values, fdr_threshold: float = 0.05) -> RankCalibration:
    """Fit a two-segment rank-curve model and return calibrated assignments.

    The model is fitted to the descending rank curve of ``values``.  It uses
    the profile likelihood of a two-segment least-squares model with unknown
    breakpoint and a uniform prior over admissible breakpoints.  The returned
    arrays are aligned to the input order.
    """
    y = np.asarray(values, dtype=float)
    if y.ndim != 1:
        raise CalibrationError("calibration values must be one-dimensional")
    n = int(y.size)
    if n < 4:
        raise CalibrationError("calibrated mode needs at least four regions")
    y = np.maximum(y, 0.0)
    if float(y.max() - y.min()) <= 0.0:
        raise CalibrationError("calibrated mode needs non-constant signals")

    # Match ROSE's tie convention: equal signals get later region-map rows a
    # better (smaller) rank number.
    order = np.array(sorted(range(n), key=lambda i: (-float(y[i]), -i)), dtype=int)
    s = y[order]

    # At least two points per segment, but keep the segments useful for very
    # large inputs without making the posterior unnecessarily coarse.
    min_seg = max(2, min(20, n // 10))
    if n < 2 * min_seg:
        min_seg = max(2, n // 4)
    if n < 2 * min_seg:
        raise CalibrationError("too few regions for a two-segment rank model")

    x = np.arange(1, n + 1, dtype=float)
    px, py = _prefix(x), _prefix(s)
    pxx, pyy, pxy = _prefix(x * x), _prefix(s * s), _prefix(x * s)

    def sse(lo: int, hi: int) -> float:
        m = hi - lo + 1
        if m <= 1:
            return 0.0
        sx = px[hi + 1] - px[lo]
        sy = py[hi + 1] - py[lo]
        sxx = pxx[hi + 1] - pxx[lo]
        syy = pyy[hi + 1] - pyy[lo]
        sxy = pxy[hi + 1] - pxy[lo]
        num = sxy - sx * sy / m
        den = sxx - sx * sx / m
        base = syy - sy * sy / m
        if den <= 0.0:
            return max(float(base), 0.0)
        return max(float(base - num * num / den), 0.0)

    ks = np.arange(min_seg, n - min_seg + 1, dtype=int)
    if ks.size == 0:
        raise CalibrationError("no admissible breakpoint for rank model")
    sse_vals = np.array([sse(0, int(k) - 1) + sse(int(k), n - 1) for k in ks], dtype=float)
    # Profile likelihood for sigma^2: SSE^{-n/2}.  Uniform prior on k.
    log_post = -0.5 * n * np.log(sse_vals + 1e-12)
    log_post -= float(log_post.max())
    post = np.exp(log_post)
    post /= float(post.sum())

    cdf = np.cumsum(post)

    def k_quantile(prob: float) -> int:
        i = int(np.searchsorted(cdf, prob, side="left"))
        i = min(max(i, 0), len(ks) - 1)
        return int(ks[i])

    k_median = k_quantile(0.5)
    k_low = k_quantile(0.025)   # smaller breakpoint / fewer calls
    k_high = k_quantile(0.975)  # larger breakpoint / more calls
    k_mean = float(np.sum(post * ks))
    n_expected = float(np.sum(post * ks))

    # Posterior probability that a region of rank r is in the super tail:
    # P(k >= r), summed over the posterior breakpoint distribution.
    suffix = np.cumsum(post[::-1])[::-1]
    rank_of_input = np.empty(n, dtype=int)
    for pos, idx in enumerate(order, start=1):
        rank_of_input[idx] = pos
    by_rank = np.zeros(n, dtype=float)
    for r in range(1, n + 1):
        i = int(np.searchsorted(ks, r, side="left"))
        by_rank[r - 1] = float(suffix[i]) if i < suffix.size else 0.0
    prob_super = by_rank[rank_of_input - 1]
    local_fdr = np.clip(1.0 - prob_super, 0.0, 1.0)
    is_calibrated = local_fdr <= float(fdr_threshold)

    # A descending vector: the 2.5% breakpoint gives the larger cutoff.
    cutoff_median = float(s[k_median - 1])
    cutoff_hi = float(s[max(k_low, 1) - 1])
    cutoff_lo = float(s[max(k_high, 1) - 1])

    return RankCalibration(
        method="bayesian_two_segment_rank_change_point",
        cutoff=cutoff_median,
        cutoff_low=cutoff_lo,
        cutoff_high=cutoff_hi,
        k_median=int(k_median),
        k_mean=k_mean,
        k_low=int(k_low),
        k_high=int(k_high),
        n=n,
        n_expected=n_expected,
        fdr_threshold=float(fdr_threshold),
        prob_super=prob_super,
        local_fdr=local_fdr,
        is_super_calibrated=is_calibrated,
        order=order,
    )
