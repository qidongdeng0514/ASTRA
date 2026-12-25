from __future__ import annotations

from astra.outputs import hockey_stick_xy


def test_hockey_stick_weak_to_strong():
    x, v = hockey_stick_xy([5.0, -1.0, 3.0, 2.0])
    assert list(x) == [1, 2, 3, 4]
    assert list(v) == [0.0, 2.0, 3.0, 5.0]
