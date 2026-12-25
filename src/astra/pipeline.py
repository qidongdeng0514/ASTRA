"""End-to-end ASTRA pipeline."""

from __future__ import annotations

import json
import logging
import os
import platform
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import __version__
from .annotation import Annotation, AnnotationError, load_annotation, resolve_annotation
from .calibration import CalibrationError, fit_rank_change_point
from .cutoff import calculate_cutoff
from .genemap import map_genes
from .genome import (
    BamInfo,
    GenomeError,
    Naming,
    build_naming,
    contig_key,
    format_alias_report,
    load_bams,
)
from .models import OutputRegion
from .outputs import (
    plot_hockey_stick,
    write_calibrated_table,
    write_gene_tables,
    write_peaks_gff,
    write_ranked_tables,
    write_region_map,
    write_rows,
    write_simple_super_bed,
    write_stitched_bed,
    write_stitched_gff,
)
from .quantify import quantify_bams
from .regions import (
    PeakError,
    PeakRegion,
    StitchedRegion,
    compute_constituent_sizes,
    drop_y_regions,
    fix_multi_tss_regions,
    parse_peaks,
    remove_promoter_peaks,
    stitch_regions,
)

log = logging.getLogger(__name__)


@dataclass
class RunConfig:
    input: str
    rankby: str
    out: str
    genome: Optional[str] = None
    annotation: Optional[str] = None
    annotation_dir: Optional[str] = None
    control: Optional[str] = None
    bams: Optional[str] = None
    stitch: int = 12500
    tss: int = 0
    extension: int = 200
    floor: int = 1
    no_rpm: bool = False
    gene_id: str = "refseq"
    chrom_prefix: str = "auto"
    keep_y: bool = False
    threads: int = 1
    force: bool = False
    allow_length_mismatch: bool = False
    input_format: str = "auto"
    annotation_format: str = "auto"
    exclude_chroms: str = ""
    # Calibrated mode is control-aware: it uses the control-subtracted ROSE
    # rank signal and a Bayesian rank-curve change-point model for local FDR.
    mode: str = "rose"
    fdr_threshold: float = 0.05
    element_type: str = "enhancer"
    mark: str = ""


@dataclass
class Prepared:
    config: RunConfig
    annotation_path: str
    annotation: Annotation
    naming: Naming
    bam_paths: List[str]
    bam_infos: List[BamInfo]
    control_index: Optional[int]
    input_name: str
    peaks_all: List[PeakRegion]
    peaks_post_tss: List[PeakRegion]
    stitched_all: List[StitchedRegion]
    final_regions: List[StitchedRegion]  # upstream fixedCollection order (after Y removal)
    gff_regions: List[StitchedRegion]  # stitched GFF is written before Y removal
    region_map_order: List[StitchedRegion]  # length-descending order
    constituent_sizes: List[int]
    peak_stats: Dict[str, int]
    region_stats: Dict[str, int]
    warnings: List[str] = field(default_factory=list)
    stitch_tag: str = ""
    stitched_suffix: str = ""


def input_stem(path: str) -> str:
    name = Path(path).name
    low = name.lower()
    if low.endswith(".gz"):
        name = name[:-3]
        low = name.lower()
    for ext in (".bed", ".gff", ".gff3", ".gtf"):
        if low.endswith(ext):
            return name[: -len(ext)]
    return name.split(".")[0]


def _unique_paths(rankby: str, control: Optional[str], bams: Optional[str]) -> Tuple[List[str], Optional[int]]:
    rank = str(Path(rankby).expanduser().resolve())
    paths = [rank]
    control_index: Optional[int] = None
    if control:
        cp = str(Path(control).expanduser().resolve())
        if cp == rank:
            raise ValueError("--control must be different from --rankby")
        paths.append(cp)
        control_index = 1
    if bams:
        for item in bams.split(","):
            item = item.strip()
            if not item:
                continue
            p = str(Path(item).expanduser().resolve())
            if p not in paths:
                paths.append(p)
    return paths, control_index


def order_by_rank_vector(rank_vector: Sequence[float]) -> List[int]:
    """Return region-map indices ordered by stitchedPeakRank.

    ROSE's R code computes ``stitchedPeakRank = n - rank(x, ties.method="first")
    + 1`` on the region-map order.  For equal signals the later row therefore
    receives the better (smaller) rank number; sorting by ``(-signal, -index)``
    reproduces that exactly.
    """
    return sorted(range(len(rank_vector)), key=lambda i: (-rank_vector[i], -i))


def prepare(config: RunConfig) -> Prepared:
    annotation_path = resolve_annotation(
        genome=config.genome,
        annotation=config.annotation,
        annotation_dir=config.annotation_dir,
    )
    bam_paths, control_index = _unique_paths(config.rankby, config.control, config.bams)
    bam_infos = load_bams(bam_paths)
    naming = build_naming(
        bam_infos,
        style=config.chrom_prefix,
        allow_length_mismatch=config.allow_length_mismatch,
    )
    log.info("Chromosome naming: %s", naming.style_summary())
    log.info("Unified output naming: %s", ", ".join(
        f"{naming.display_for(t)}" for t in naming.target_tokens[:6]
    ) + (" ..." if len(naming.target_tokens) > 6 else ""))
    alias_report = format_alias_report(naming)
    if alias_report:
        log.info(alias_report)

    annotation = load_annotation(
        str(annotation_path), naming.target_tokens,
        annotation_format=config.annotation_format,
    )
    log.info(
        "Annotation: %s (%d transcripts, %d unique TSS, %d genes)",
        annotation_path,
        annotation.stats.get("kept_transcripts", 0),
        annotation.stats.get("unique_tss", 0),
        annotation.stats.get("unique_genes", 0),
    )

    peaks_all, peak_stats = parse_peaks(config.input, naming, config.input_format)
    log.info("Peaks: %d/%d kept (format auto-detected)", peak_stats["kept"], peak_stats["total_rows"])

    warnings: List[str] = []
    excluded_tokens = {
        contig_key(x.strip())
        for x in (config.exclude_chroms or "").split(",")
        if x.strip()
    }
    excluded_peak_count = 0
    if excluded_tokens:
        before = len(peaks_all)
        peaks_all = [p for p in peaks_all if p.chrom not in excluded_tokens]
        excluded_peak_count = before - len(peaks_all)
        log.info(
            "Chromosome exclusion: removed %d peak(s) on %s",
            excluded_peak_count,
            ", ".join(sorted(excluded_tokens)),
        )
        if not peaks_all:
            raise PeakError("No peaks remain after --exclude-chroms")
    if peak_stats.get("dropped_unknown_contig"):
        warnings.append(
            f"{peak_stats['dropped_unknown_contig']} peaks dropped because their contig is not in the ranking BAM"
        )
    if peak_stats.get("dropped_invalid_coord"):
        warnings.append(f"{peak_stats['dropped_invalid_coord']} peaks dropped for invalid coordinates")
    if peak_stats.get("dropped_out_of_bounds"):
        warnings.append(f"{peak_stats['dropped_out_of_bounds']} peaks dropped because they are outside contig bounds")
    if peak_stats.get("dropped_duplicate"):
        warnings.append(f"{peak_stats['dropped_duplicate']} duplicate peak loci removed")
    if peak_stats.get("renamed_duplicate_ids"):
        warnings.append(f"{peak_stats['renamed_duplicate_ids']} duplicate peak IDs renamed")
    if peak_stats.get("invalid_strand"):
        warnings.append(f"{peak_stats['invalid_strand']} GFF strands were invalid and set to '.'")
    if annotation.stats.get("skipped_invalid"):
        warnings.append(f"{annotation.stats['skipped_invalid']} annotation rows skipped as invalid")
    for a in naming.ambiguity:
        warnings.append(f"Ambiguous contig alias: {a}")

    peaks_post_tss = list(peaks_all)
    removed_tss = 0
    if config.tss > 0:
        peaks_post_tss, removed_tss = remove_promoter_peaks(peaks_all, annotation, config.tss)
        log.info("TSS exclusion: removed %d peak(s) contained in +/-%d bp of a TSS", removed_tss, config.tss)
    if not peaks_post_tss:
        raise PeakError("No peaks remain after TSS exclusion; try a smaller --tss")

    stitched_all = stitch_regions(peaks_post_tss, config.stitch)
    log.info("Stitched %d peak(s) into %d region(s) (window=%d bp)", len(peaks_post_tss), len(stitched_all), config.stitch)
    final_regions = list(stitched_all)
    replaced_multi_tss = 0
    if config.tss > 0:
        final_regions, replaced_multi_tss = fix_multi_tss_regions(final_regions, annotation)
        if replaced_multi_tss:
            log.info("TSS multi-gene rule: replaced %d stitched region(s) with original peaks", replaced_multi_tss)

    # Upstream writes the stitched GFF before removing chrY from the ranking
    # table, so keep a copy with chromosome Y for the GFF output.
    gff_regions = list(final_regions)
    y_removed = 0
    if not config.keep_y:
        final_regions, y_removed = drop_y_regions(final_regions)
    if not final_regions:
        raise PeakError("No stitched regions remain after filtering")

    region_map_order = sorted(final_regions, key=lambda r: -r.length)
    constituent_sizes = compute_constituent_sizes(region_map_order, peaks_all)

    region_stats = {
        "peaks_input": len(peaks_all),
        "peaks_after_tss": len(peaks_post_tss),
        "tss_removed_peaks": removed_tss,
        "stitched_regions": len(stitched_all),
        "multi_tss_replaced": replaced_multi_tss,
        "y_removed": y_removed,
        "excluded_chrom_peaks": excluded_peak_count,
        "regions": len(final_regions),
    }

    # Warn when a BAM or annotation does not cover a contig used by the data.
    used_tokens = {r.chrom for r in final_regions}
    for bam in naming.bams:
        missing = sorted(t for t in used_tokens if not bam.aliases_for(t))
        if missing:
            warnings.append(
                f"BAM {bam.name} has no contig for {len(missing)} used chromosome(s): "
                + ", ".join(naming.display_for(t) for t in missing[:8])
            )
    ann_tokens = set(annotation.transcripts_by_chrom)
    missing_ann = sorted(t for t in used_tokens if t not in ann_tokens)
    if missing_ann:
        warnings.append(
            "Annotation has no transcripts for used chromosome(s): "
            + ", ".join(naming.display_for(t) for t in missing_ann[:8])
        )
    for w in warnings:
        log.warning(w)

    suffix = "_TSS_DISTAL" if config.tss > 0 else ""
    stitch_tag = str(config.stitch / 1000.0)
    return Prepared(
        config=config,
        annotation_path=str(annotation_path),
        annotation=annotation,
        naming=naming,
        bam_paths=bam_paths,
        bam_infos=bam_infos,
        control_index=control_index,
        input_name=input_stem(config.input),
        peaks_all=peaks_all,
        peaks_post_tss=peaks_post_tss,
        stitched_all=stitched_all,
        final_regions=final_regions,
        gff_regions=gff_regions,
        region_map_order=region_map_order,
        constituent_sizes=constituent_sizes,
        peak_stats=peak_stats,
        region_stats=region_stats,
        warnings=warnings,
        stitch_tag=stitch_tag,
        stitched_suffix=suffix,
    )


def log_check(prepared: Prepared) -> None:
    cfg = prepared.config
    log.info("ASTRA check passed")
    log.info("Annotation: %s", prepared.annotation_path)
    for bam in prepared.naming.bams:
        mmr = round(bam.mapped / 1_000_000.0, 4)
        log.info(
            "BAM: %s (%s, %d mapped, MMR=%s, %d contigs)",
            bam.name,
            "chr" if any(n.lower().startswith("chr") for n, _ in bam.contigs) else "no-chr",
            bam.mapped,
            mmr,
            len(bam.contigs),
        )
    log.info(
        "Peaks: %d kept / %d rows (%d dropped unknown contig, %d invalid, %d duplicate)",
        prepared.peak_stats.get("kept", 0),
        prepared.peak_stats.get("total_rows", 0),
        prepared.peak_stats.get("dropped_unknown_contig", 0),
        prepared.peak_stats.get("dropped_invalid_coord", 0),
        prepared.peak_stats.get("dropped_duplicate", 0),
    )
    log.info(
        "Regions: %d final (%d stitched clusters, stitch=%d bp, tss=%d bp)",
        prepared.region_stats["regions"],
        prepared.region_stats["stitched_regions"],
        cfg.stitch,
        cfg.tss,
    )
    log.info("Warnings: %d", len(prepared.warnings))


def _versions() -> Dict[str, str]:
    out = {
        "ASTRA": __version__,
        "python": platform.python_version(),
    }
    for name in ("pysam", "numpy", "matplotlib"):
        try:
            mod = __import__(name)
            out[name] = getattr(mod, "__version__", "unknown")
        except Exception:
            out[name] = "missing"
    return out


def run_pipeline(prepared: Prepared, out_dir: str) -> Dict[str, object]:
    start_time = time.monotonic()
    cfg = prepared.config
    out = Path(out_dir).expanduser().resolve()
    out.mkdir(parents=True, exist_ok=True)
    gff_dir = out / "gff"
    gff_dir.mkdir(parents=True, exist_ok=True)

    input_name = prepared.input_name
    stitched_tag = f"{input_name}_{prepared.stitch_tag}KB_STITCHED{prepared.stitched_suffix}"
    stitched_gff_path = gff_dir / f"{stitched_tag}.gff"
    peaks_gff_path = gff_dir / f"{input_name}.gff"
    region_map_path = out / f"{stitched_tag}_REGION_MAP.txt"

    # Normalised input GFF (pre-TSS) and stitched GFF.
    write_peaks_gff(prepared.peaks_all, peaks_gff_path, prepared.naming)
    write_stitched_gff(prepared.gff_regions, stitched_gff_path, prepared.naming)

    log.info("Quantifying %d BAM(s) over %d region(s)", len(prepared.bam_paths), len(prepared.region_map_order))
    quant = quantify_bams(
        prepared.naming,
        prepared.bam_paths,
        prepared.region_map_order,
        extension=cfg.extension,
        floor=cfg.floor,
        no_rpm=cfg.no_rpm,
        threads=cfg.threads,
        logger=log,
    )

    # Build output region records in region-map (length-descending) order.
    out_regions: List[OutputRegion] = []
    for i, r in enumerate(prepared.region_map_order):
        out_regions.append(
            OutputRegion(
                id=r.id,
                token=r.chrom,
                chrom=prepared.naming.display_for(r.chrom),
                start=r.start,
                end=r.end,
                count=r.count,
                constituent_size=prepared.constituent_sizes[i],
                signals=[quant.signals[b][i] for b in range(len(prepared.bam_paths))],
            )
        )

    # Hockey-stick vector: treatment minus control (or treatment alone).
    if prepared.control_index is not None:
        ci = prepared.control_index
        rank_vector = [
            max(0.0, out_regions[i].signals[0] - out_regions[i].signals[ci])
            for i in range(len(out_regions))
        ]
    else:
        rank_vector = [max(0.0, r.signals[0]) for r in out_regions]

    # Diagnostic for the common CUT&RUN failure mode: one mitochondrial region
    # dominates the distribution and ROSE's max-based slope inflates the
    # cutoff.  Do not drop MT automatically; warn and suggest an explicit rerun.
    if len(rank_vector) >= 2:
        top_i = max(range(len(rank_vector)), key=lambda i: rank_vector[i])
        second = max(v for j, v in enumerate(rank_vector) if j != top_i)
        top_val = rank_vector[top_i]
        if (
            out_regions[top_i].token == "M"
            and top_val > 0
            and (second <= 0 or top_val / second >= 5.0)
        ):
            msg = (
                f"Mitochondrial region {out_regions[top_i].id} dominates the signal "
                f"distribution ({top_val:.4g} vs next {second:.4g}); the ROSE cutoff "
                "is max-sensitive. For nuclear super-enhancers consider "
                "--exclude-chroms MT (or chrM)."
            )
            log.warning(msg)
            prepared.warnings.append(msg)

    cutoff_res = calculate_cutoff(rank_vector)
    log.info(
        "Cutoff: %.4f (x=%d, x_min=%.5f, n=%d) -> %d super-stitched region(s)",
        cutoff_res.cutoff,
        cutoff_res.x,
        cutoff_res.x_min,
        cutoff_res.n,
        sum(1 for v in rank_vector if v > cutoff_res.cutoff),
    )

    # Assign ranks and super status using ROSE's tie semantics.
    order = order_by_rank_vector(rank_vector)
    for pos, idx in enumerate(order, start=1):
        out_regions[idx].rank = pos
        out_regions[idx].is_super = rank_vector[idx] > cutoff_res.cutoff
        out_regions[idx].rank_signal = float(rank_vector[idx])
    by_rank = [out_regions[i] for i in order]

    # Optional control-aware calibration.  The default ROSE outputs above are
    # never changed by this block; calibrated fields live in a separate table.
    calibration = None
    if cfg.mode == "calibrated":
        if prepared.control_index is None:
            raise ValueError(
                "--mode calibrated requires --control (the FDR calibration is "
                "based on the control-subtracted rank signal)"
            )
        try:
            calibration = fit_rank_change_point(rank_vector, cfg.fdr_threshold)
        except CalibrationError as exc:
            raise ValueError(f"Calibration failed: {exc}") from exc
        for idx, r in enumerate(out_regions):
            r.posterior_prob = float(calibration.prob_super[idx])
            r.local_fdr = float(calibration.local_fdr[idx])
            r.is_super_calibrated = bool(calibration.is_super_calibrated[idx])
        n_cal = sum(1 for r in out_regions if r.is_super_calibrated)
        log.info(
            "Calibrated cutoff (posterior median): %.4f (90%% CI %.4f-%.4f; "
            "k=%d, expected=%.1f) -> %d at local FDR <= %g",
            calibration.cutoff,
            calibration.cutoff_low,
            calibration.cutoff_high,
            calibration.k_median,
            calibration.n_expected,
            n_cal,
            cfg.fdr_threshold,
        )

    write_region_map(out_regions, [b.name for b in prepared.bam_infos], region_map_path)
    all_table, super_table = write_ranked_tables(
        out,
        input_name,
        region_map_path,
        prepared.bam_infos[0].name,
        cutoff_res.cutoff,
        by_rank,
        [b.name for b in prepared.bam_infos],
    )
    bed_path = write_stitched_bed(
        out,
        input_name,
        region_map_path,
        prepared.bam_infos[0].name,
        cutoff_res.cutoff,
        out_regions,
        rank_vector,
    )
    simple_super_bed = write_simple_super_bed(out, input_name, by_rank)
    calibrated_path = None
    if calibration is not None:
        calibrated_path = write_calibrated_table(out, input_name, by_rank, calibration)
    plot_path = out / f"{input_name}_Plot_points.png"
    plot_hockey_stick(rank_vector, cutoff_res.cutoff, sum(1 for v in rank_vector if v > cutoff_res.cutoff), plot_path)

    # Gene mapping (All and Super).  ROSE_main invokes geneMapper with
    # "-r TRUE", i.e. RefSeq IDs in REGION_TO_GENE; --gene-id symbol changes it.
    by_refseq = cfg.gene_id == "refseq"
    all_r2g, all_g2r = map_genes(by_rank, prepared.annotation, by_refseq=by_refseq)
    super_by_rank = [r for r in by_rank if r.is_super]
    super_r2g, super_g2r = map_genes(super_by_rank, prepared.annotation, by_refseq=by_refseq)
    all_gene_paths = write_gene_tables(out, f"{input_name}_AllStitched", all_r2g, all_g2r)
    super_gene_paths = write_gene_tables(out, f"{input_name}_SuperStitched", super_r2g, super_g2r)

    elapsed = time.monotonic() - start_time
    output_files = [
        str(peaks_gff_path.relative_to(out)),
        str(stitched_gff_path.relative_to(out)),
        region_map_path.name,
        all_table.name,
        super_table.name,
        bed_path.name,
        simple_super_bed.name,
        plot_path.name,
        all_gene_paths[0].name,
        all_gene_paths[1].name,
        super_gene_paths[0].name,
        super_gene_paths[1].name,
    ]
    if calibrated_path is not None:
        output_files.append(calibrated_path.name)
    manifest = {
        "tool": "ASTRA",
        "version": __version__,
        "created": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "elapsed_seconds": round(elapsed, 3),
        "command": " ".join(sys.argv),
        "versions": _versions(),
        "parameters": {
            "input": str(Path(cfg.input).resolve()),
            "annotation": prepared.annotation_path,
            "rankby": prepared.bam_paths[0],
            "control": prepared.bam_paths[prepared.control_index] if prepared.control_index is not None else None,
            "additional_bams": prepared.bam_paths[(prepared.control_index or 0) + 1 :],
            "stitch": cfg.stitch,
            "tss": cfg.tss,
            "extension": cfg.extension,
            "floor": cfg.floor,
            "rpm": not cfg.no_rpm,
            "gene_id": cfg.gene_id,
            "annotation_format": cfg.annotation_format,
            "exclude_chroms": cfg.exclude_chroms,
            "chrom_prefix": cfg.chrom_prefix,
            "keep_y": cfg.keep_y,
            "threads": cfg.threads,
            "mode": cfg.mode,
            "fdr_threshold": cfg.fdr_threshold,
            "element_type": cfg.element_type,
            "mark": cfg.mark,
        },
        "bams": [
            {
                "name": b.name,
                "path": b.path,
                "mapped": b.mapped,
                "mmr": quant.mmr[i],
                "n_contigs": len(b.contigs),
            }
            for i, b in enumerate(prepared.bam_infos)
        ],
        "annotation_stats": prepared.annotation.stats,
        "peak_stats": prepared.peak_stats,
        "region_stats": prepared.region_stats,
        "cutoff": {
            "value": cutoff_res.cutoff,
            "x": cutoff_res.x,
            "x_min": cutoff_res.x_min,
            "objective": cutoff_res.objective,
            "n": cutoff_res.n,
            "over_median": cutoff_res.over_median,
            "over_mean": cutoff_res.over_mean,
            "n_super": sum(1 for r in out_regions if r.is_super),
        },
        "calibration": None if calibration is None else {
            "method": calibration.method,
            "cutoff": calibration.cutoff,
            "cutoff_ci": [calibration.cutoff_low, calibration.cutoff_high],
            "k_median": calibration.k_median,
            "k_mean": calibration.k_mean,
            "n_expected": calibration.n_expected,
            "fdr_threshold": calibration.fdr_threshold,
            "n_calibrated": sum(1 for r in out_regions if r.is_super_calibrated),
            "rose_set_mean_local_fdr": (
                sum(r.local_fdr for r in out_regions if r.is_super)
                / max(sum(1 for r in out_regions if r.is_super), 1)
            ),
            "control_calibrated": prepared.control_index is not None,
        },
        "warnings": prepared.warnings,
        "outputs": output_files,
    }
    manifest_path = out / f"{input_name}.astra.json"
    with open(manifest_path, "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2, ensure_ascii=False)
        fh.write("\n")

    log.info(
        "Finished in %.1f s. %d stitched region(s), %d super-stitched region(s).",
        elapsed,
        len(out_regions),
        manifest["cutoff"]["n_super"],
    )
    log.info("Results: %s", out)
    return manifest
