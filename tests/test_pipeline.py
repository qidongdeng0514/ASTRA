from __future__ import annotations

from astra.pipeline import order_by_rank_vector


def test_rank_ties_follow_rose_later_row_first():
    # R: stitchedPeakRank = n - rank(x, ties.method="first") + 1.
    # For equal signals, the later region-map row gets the better rank.
    assert order_by_rank_vector([5.0, 5.0, 6.0]) == [2, 1, 0]
    assert order_by_rank_vector([5.0, 5.0, 5.0]) == [2, 1, 0]


def test_rank_descending():
    assert order_by_rank_vector([1.0, 4.0, 2.0, 3.0]) == [1, 3, 2, 0]
