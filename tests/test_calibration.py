from __future__ import annotations

import numpy as np
import pytest

from astra.calibration import CalibrationError, fit_rank_change_point


def _two_segment_values():
    # Ranks 1..20 are the super tail; ranks 21..100 are the ordinary body.
    top = 1000.0 - 5.0 * np.arange(1, 21)
    body = 400.0 - 2.0 * np.arange(1, 81)
    values = np.concatenate([top, body])
    # Calibration must align results back to the input order, not just rank.
    rng = np.random.default_rng(7)
    perm = rng.permutation(values.size)
    return values, values[perm], perm


def test_rank_change_point_recovers_tail():
    sorted_vals, shuffled, perm = _two_segment_values()
    cal = fit_rank_change_point(shuffled, fdr_threshold=0.05)

    assert cal.n == shuffled.size
    assert cal.k_median == pytest.approx(20, abs=3)
    assert cal.cutoff_low <= cal.cutoff <= cal.cutoff_high
    assert cal.cutoff > 200.0

    # Top-tail values should have high posterior probability in the original
    # order after undoing the permutation.
    restored = np.empty_like(cal.prob_super)
    restored[perm] = cal.prob_super
    assert restored[:20].mean() > 0.9
    assert restored[20:].mean() < 0.1
    assert cal.is_super_calibrated.sum() >= 15
    assert cal.n_expected > 15


def test_rank_change_point_threshold_monotonic():
    _, shuffled, _ = _two_segment_values()
    loose = fit_rank_change_point(shuffled, fdr_threshold=0.5)
    tight = fit_rank_change_point(shuffled, fdr_threshold=0.001)
    assert loose.is_super_calibrated.sum() >= tight.is_super_calibrated.sum()


def test_rank_change_point_rejects_degenerate_input():
    with pytest.raises(CalibrationError):
        fit_rank_change_point([1.0, 1.0, 1.0, 1.0])
    with pytest.raises(CalibrationError):
        fit_rank_change_point([1.0, 2.0, 3.0])
