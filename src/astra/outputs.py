"""Output writers compatible with the original ROSE file names/formats."""

from __future__ import annotations

import datetime
import math
from pathlib import Path
from typing import Iterable, List, Sequence

from .genome import Naming
from .models import OutputRegion
from .regions import PeakRegion, StitchedRegion


def fmt_signal(x: float) -> str:
    # R's write.table uses as.character(), i.e. roughly 15 significant digits.
    return format(float(x), ".15g")


def fmt_raw(x: float) -> str:
    # Python's str() is what the original region-map writer used.
    return str(float(x))


def write_rows(path: Path, rows: Iterable[Sequence[object]], sep: str = "\t") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        for row in rows:
            fh.write(sep.join(str(x) for x in row))
            fh.write("\n")
    tmp.replace(path)


def write_peaks_gff(peaks: Sequence[PeakRegion], path: Path, naming: Naming) -> None:
    rows = []
    for p in peaks:
        rows.append(
            [naming.display_for(p.chrom), p.id, "", p.start, p.end, p.score, p.strand, "", p.id]
        )
    write_rows(path, rows)


def write_stitched_gff(regions: Sequence[StitchedRegion], path: Path, naming: Naming) -> None:
    rows = []
    for r in regions:
        rows.append(
            [naming.display_for(r.chrom), r.id, "", r.start, r.end, "", r.strand, "", r.id]
        )
    write_rows(path, rows)


def write_region_map(
    regions: Sequence[OutputRegion],
    bam_names: Sequence[str],
    path: Path,
) -> None:
    rows: List[List[object]] = []
    rows.append(
        ["REGION_ID", "CHROM", "START", "STOP", "NUM_LOCI", "CONSTITUENT_SIZE"]
        + list(bam_names)
    )
    for r in regions:
        rows.append(
            [
                r.id,
                r.chrom,
                r.start,
                r.end,
                r.count,
                r.constituent_size,
            ]
            + [fmt_raw(s) for s in r.signals]
        )
    write_rows(path, rows)


def _table_description(
    input_name: str,
    region_map_path: Path,
    rank_bam_name: str,
    cutoff: float,
) -> List[str]:
    created = datetime.datetime.now().strftime("%b %d %Y")
    return [
        f"#{input_name} Stitched Peaks",
        f"#Created from {region_map_path}",
        f"#Ranked by {rank_bam_name}",
        f"#Using cutoff of {fmt_signal(cutoff)} for Super-Stitched Peaks",
        f"#Created on {created} ",
    ]


def _table_rows(
    regions: Sequence[OutputRegion],
    bam_names: Sequence[str],
) -> List[List[str]]:
    rows: List[List[str]] = []
    header = [
        "REGION_ID",
        "CHROM",
        "START",
        "STOP",
        "NUM_LOCI",
        "CONSTITUENT_SIZE",
    ] + list(bam_names) + ["stitchedPeakRank", "isSuper"]
    rows.append(header)
    for r in regions:
        rows.append(
            [
                r.id,
                r.chrom,
                str(r.start),
                str(r.end),
                str(r.count),
                str(r.constituent_size),
            ]
            + [fmt_signal(s) for s in r.signals]
            + [str(r.rank), "1" if r.is_super else "0"]
        )
    return rows


def write_ranked_tables(
    out_dir: Path,
    input_name: str,
    region_map_path: Path,
    rank_bam_name: str,
    cutoff: float,
    regions_by_rank: Sequence[OutputRegion],
    bam_names: Sequence[str],
) -> tuple[Path, Path]:
    desc = _table_description(input_name, region_map_path, rank_bam_name, cutoff)
    all_path = out_dir / f"{input_name}_AllStitched.table.txt"
    super_path = out_dir / f"{input_name}_SuperStitched.table.txt"
    write_rows(all_path, desc + _table_rows(regions_by_rank, bam_names))
    super_regions = [r for r in regions_by_rank if r.is_super]
    write_rows(super_path, desc + _table_rows(super_regions, bam_names))
    return all_path, super_path


def write_calibrated_table(
    out_dir: Path,
    input_name: str,
    regions_by_rank: Sequence[OutputRegion],
    calibration,
) -> Path:
    """Write the optional Bayesian rank-curve calibration table."""
    path = out_dir / f"{input_name}_Calibrated.table.txt"
    rows: List[List[object]] = [
        ["#ASTRA calibrated mode"],
        [f"#method={calibration.method}"],
        [f"#posterior_median_cutoff={fmt_signal(calibration.cutoff)}"],
        [f"#cutoff_ci_lo={fmt_signal(calibration.cutoff_low)}"],
        [f"#cutoff_ci_hi={fmt_signal(calibration.cutoff_high)}"],
        [f"#local_fdr_threshold={calibration.fdr_threshold}"],
        [
            "REGION_ID",
            "CHROM",
            "START",
            "STOP",
            "NUM_LOCI",
            "CONSTITUENT_SIZE",
            "stitchedPeakRank",
            "ROSE_signal",
            "isSuper_ROSE",
            "posterior_probability",
            "local_fdr",
            "isSuper_calibrated",
        ],
    ]
    for r in regions_by_rank:
        rows.append(
            [
                r.id,
                r.chrom,
                r.start,
                r.end,
                r.count,
                r.constituent_size,
                r.rank,
                fmt_signal(r.rank_signal),
                "1" if r.is_super else "0",
                f"{r.posterior_prob:.6g}",
                f"{r.local_fdr:.6g}",
                "1" if r.is_super_calibrated else "0",
            ]
        )
    write_rows(path, rows)
    return path


def _scores_from_rank_vector(rank_vector: Sequence[float]) -> List[int]:
    # R: score <- length - rank(x, ties.method="first") + 1
    n = len(rank_vector)
    order = sorted(range(n), key=lambda i: (rank_vector[i], i))
    ranks = [0] * n
    for pos, i in enumerate(order, start=1):
        ranks[i] = pos
    return [n - r + 1 for r in ranks]


def write_stitched_bed(
    out_dir: Path,
    input_name: str,
    region_map_path: Path,
    rank_bam_name: str,
    cutoff: float,
    regions_map_order: Sequence[OutputRegion],
    rank_vector: Sequence[float],
) -> Path:
    """Write the UCSC track file with all stitched and super-stitched rows."""
    scores = _scores_from_rank_vector(rank_vector)
    desc = _table_description(input_name, region_map_path, rank_bam_name, cutoff)
    track_desc = "\t".join(x.lstrip("#") for x in desc)
    tname = rank_bam_name.replace(" ", "_") + "_Stitched"
    path = out_dir / f"{input_name}_Stitched_withSuper.bed"
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(
            f'track name="{tname}" description="{track_desc}" itemRGB=On color=0,0,0\n'
        )
        for r, score in zip(regions_map_order, scores):
            fh.write("\t".join([r.chrom, str(r.start), str(r.end), r.id, str(score)]) + "\n")
        fh.write(
            f'\ntrack name="Super_{tname}" description="Super {track_desc}" itemRGB=On color=255,0,0\n'
        )
        for r, score in zip(regions_map_order, scores):
            if r.is_super:
                fh.write("\t".join([r.chrom, str(r.start), str(r.end), r.id, str(score)]) + "\n")
    tmp.replace(path)
    return path


def write_simple_super_bed(
    out_dir: Path,
    input_name: str,
    regions_by_rank: Sequence[OutputRegion],
) -> Path:
    path = out_dir / f"{input_name}_SuperStitched.bed"
    rows = [
        [r.chrom, r.start, r.end, r.id]
        for r in regions_by_rank
        if r.is_super
    ]
    write_rows(path, rows)
    return path


def hockey_stick_xy(rank_vector: Sequence[float]):
    """Return x=1..n and the signals sorted weak-to-strong.

    ROSE's hockey-stick plot puts the lowest signal on the left and the highest
    on the right (the x-axis is the ranked-stitched-peak position).  Keeping
    this orientation makes the cutoff line and the super-enhancer tail easy to
    read and matches ROSE_callSuper.R's plot.
    """
    import numpy as np

    vals = np.maximum(np.asarray(list(rank_vector), dtype=float), 0.0)
    vals = np.sort(vals, kind="stable")
    return np.arange(1, len(vals) + 1), vals


def plot_hockey_stick(
    rank_vector: Sequence[float],
    cutoff: float,
    n_super: int,
    path: Path,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x, v = hockey_stick_xy(rank_vector)
    n = len(v)
    fig, ax = plt.subplots(figsize=(6, 6), dpi=100)
    ax.plot(x, v, color="red", lw=2)
    ax.scatter(x, v, color="red", s=16, zorder=2)
    ax.axhline(cutoff, color="grey", ls="--", lw=1)
    # ROSE_callSuper.R uses n - nSuper for the vertical line.
    ax.axvline(n - n_super, color="grey", ls="--", lw=1)
    ymax = float(v.max()) if n else 0.0
    ax.text(
        0.03,
        0.75,
        f"Cutoff used: {fmt_signal(cutoff)}\nSuper-Stitched peaks identified: {n_super}",
        transform=ax.transAxes,
        va="top",
    )
    ax.set_xlabel("Stitched peaks")
    ax.set_ylabel("Signal")
    ax.set_title("ASTRA hockey stick")
    if ymax <= 0:
        ax.set_ylim(-0.01, 1)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)


def write_gene_tables(
    out_dir: Path,
    prefix: str,
    region_rows: Sequence[Sequence[object]],
    gene_rows: Sequence[Sequence[object]],
) -> tuple[Path, Path]:
    r_path = out_dir / f"{prefix}_REGION_TO_GENE.txt"
    g_path = out_dir / f"{prefix}_GENE_TO_REGION.txt"
    write_rows(r_path, region_rows)
    write_rows(g_path, gene_rows)
    return r_path, g_path
