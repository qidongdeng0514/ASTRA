"""Python port of ROSE's R-based hockey-stick cutoff.

ROSE_callSuper.R uses R's ``optimize()`` (Brent's fmin) on the step function
``numPts_below_line``.  A naive global search over integer x gives a different
result (the objective is evaluated at non-integer x in R), so we port the
exact Brent loop and the exact R indexing semantics.  The result reproduces
ROSE_callSuper.R for the same sorted vector.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Iterable, List

import numpy as np


@dataclass
class CutoffResult:
    cutoff: float
    x: int
    x_min: float
    objective: int
    over_median: float
    over_mean: float
    n: int


def _brent_fmin(ax: float, bx: float, f, tol: float) -> float:
    # Port of Brent_fmin from R's src/library/stats/src/optimize.c.
    c = (3.0 - math.sqrt(5.0)) * 0.5
    eps = math.sqrt(2.220446049250313e-16)
    a = float(ax)
    b = float(bx)
    v = a + c * (b - a)
    w = v
    x = v
    d = 0.0
    e = 0.0
    fx = f(x)
    fv = fx
    fw = fx
    tol3 = tol / 3.0

    while True:
        xm = (a + b) * 0.5
        tol1 = eps * abs(x) + tol3
        t2 = tol1 * 2.0
        if abs(x - xm) <= t2 - (b - a) * 0.5:
            break
        p = 0.0
        q = 0.0
        r = 0.0
        if abs(e) > tol1:
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = (q - r) * 2.0
            if q > 0.0:
                p = -p
            else:
                q = -q
            r = e
            e = d
        if abs(p) >= abs(q * 0.5 * r) or p <= q * (a - x) or p >= q * (b - x):
            if x < xm:
                e = b - x
            else:
                e = a - x
            d = c * e
        else:
            d = p / q
            u = x + d
            if u - a < t2 or b - u < t2:
                d = tol1
                if x >= xm:
                    d = -d
        if abs(d) >= tol1:
            u = x + d
        elif d > 0.0:
            u = x + tol1
        else:
            u = x - tol1
        fu = f(u)
        if fu <= fx:
            if u < x:
                b = x
            else:
                a = x
            v = w
            w = x
            x = u
            fv = fw
            fw = fx
            fx = fu
        else:
            if u < x:
                a = u
            else:
                b = u
            if fu <= fw or w == x:
                v = w
                fv = fw
                w = u
                fw = fu
            elif fu <= fv or v == x or v == w:
                v = u
                fv = fu
    return x


def calculate_cutoff(values: Iterable[float]) -> CutoffResult:
    """Return the ROSE absolute cutoff and its corresponding rank."""
    v = np.asarray(list(values), dtype=float)
    if v.size == 0:
        raise ValueError("Cannot calculate a cutoff from an empty signal vector")
    v = np.sort(v)
    v[v < 0.0] = 0.0
    n = int(v.size)
    slope = (float(v[-1]) - float(v[0])) / float(n)
    xp = np.arange(1, n + 1, dtype=float)

    def objective(x: float) -> int:
        # R uses numeric indexing: v[x] truncates x; Python index is x-1.
        j = int(x) - 1
        if j < 0:
            j = 0
        elif j >= n:
            j = n - 1
        b = float(v[j]) - slope * x
        return int(np.count_nonzero(v <= (xp * slope + b)))

    if n == 1:
        x_min = 1.0
        obj = objective(1.0)
    else:
        tol = 2.220446049250313e-16 ** 0.25
        x_min = _brent_fmin(1.0, float(n), objective, tol)
        obj = objective(x_min)
    x = int(math.floor(x_min))
    if x < 1:
        x = 1
    elif x > n:
        x = n
    y = float(v[x - 1])
    med = float(np.median(v))
    mean = float(np.mean(v))
    return CutoffResult(
        cutoff=y,
        x=x,
        x_min=float(x_min),
        objective=obj,
        over_median=(y / med) if med != 0 else float("inf"),
        over_mean=(y / mean) if mean != 0 else float("inf"),
        n=n,
    )
