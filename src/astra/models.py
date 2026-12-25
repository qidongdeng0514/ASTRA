"""Small shared data models."""

from __future__ import annotations

from dataclasses import dataclass
from typing import List


@dataclass
class OutputRegion:
    id: str
    token: str
    chrom: str  # display name
    start: int
    end: int
    count: int
    constituent_size: int
    signals: List[float]
    rank: int = 0
    is_super: bool = False
    # Filled only in calibrated mode; defaults leave ROSE-mode records unchanged.
    rank_signal: float = 0.0
    posterior_prob: float = 0.0
    local_fdr: float = 1.0
    is_super_calibrated: bool = False
