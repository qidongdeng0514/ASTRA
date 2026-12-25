from __future__ import annotations

import pytest

from astra.cutoff import calculate_cutoff


def test_cutoff_matches_r_optimize():
    # Expected values were produced by ROSE_callSuper.R's calculate_cutoff().
    v = [0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100,
         0, 3, 12, 25, 35, 45, 55, 65, 75, 85, 95]
    res = calculate_cutoff(v)
    assert res.x == 6
    assert res.cutoff == 12.0
    assert sum(1 for x in v if max(0.0, x) > res.cutoff) == 17


def test_cutoff_ties_and_small_values():
    v2 = [1, 1, 1, 2, 2, 3, 4, 5, 8, 13, 21, 34, 55, 89]
    res = calculate_cutoff(v2)
    assert res.x == 9
    assert res.cutoff == 8.0
    assert sum(1 for x in v2 if x > res.cutoff) == 5


def test_cutoff_clips_negative_values():
    v3 = [-5, 0, 0, 1, 2, 3, 4, 5]
    res = calculate_cutoff(v3)
    assert res.x == 3
    assert res.cutoff == 0.0
    assert res.n == 8


def test_cutoff_single_value():
    res = calculate_cutoff([4.5])
    assert res.x == 1
    assert res.cutoff == 4.5


def test_cutoff_empty():
    with pytest.raises(ValueError):
        calculate_cutoff([])
