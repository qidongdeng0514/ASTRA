"""Command-line interface for ASTRA."""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path
from typing import Optional

from . import __version__
from .annotation import AnnotationError
from .genome import GenomeError
from .pipeline import RunConfig, input_stem, log_check, prepare, run_pipeline
from .quantify import QuantifyError
from .regions import PeakError

logger = logging.getLogger("astra")


def _setup_logging(log_path: Optional[Path] = None) -> None:
    root = logging.getLogger("astra")
    root.setLevel(logging.INFO)
    root.propagate = False
    root.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s", "%Y-%m-%d %H:%M:%S")
    sh = logging.StreamHandler(sys.stderr)
    sh.setFormatter(fmt)
    root.addHandler(sh)
    if log_path is not None:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(log_path, mode="w", encoding="utf-8")
        fh.setFormatter(fmt)
        root.addHandler(fh)


def _add_common(p: argparse.ArgumentParser) -> None:
    p.add_argument("-i", "--input", required=True, help="BED/GFF peak file (constituent enhancers)")
    p.add_argument("-r", "--rankby", required=True, help="BAM used to rank enhancers")
    p.add_argument("-c", "--control", default=None, help="Control/input BAM (subtracted from the ranking BAM)")
    p.add_argument(
        "-b",
        "--bams",
        default=None,
        help="Comma-separated additional BAMs to quantify (not used for the cutoff)",
    )
    p.add_argument("-g", "--genome", default=None, help="Genome build, e.g. hg38, hg19, mm10, mm39")
    p.add_argument("--annotation", default=None, help="Path to a UCSC refGene/refSeq annotation file")
    p.add_argument(
        "--annotation-dir",
        default=None,
        help="Directory containing <genome>_refseq.ucsc (also set ASTRA_ANNOTATIONS to persist it; legacy ROSE_NG_ANNOTATIONS is accepted)",
    )
    p.add_argument(
        "--input-format",
        choices=["auto", "bed", "gff"],
        default="auto",
        help="Peak file format (default: auto-detect)",
    )
    p.add_argument(
        "--annotation-format",
        choices=["auto", "refseq", "gtf"],
        default="auto",
        help="Annotation format: UCSC refGene-like table, Ensembl GTF, or auto (default)",
    )
    p.add_argument(
        "--exclude-chroms",
        default="",
        help="Comma-separated chromosomes to drop before stitching (e.g. MT or chrM)",
    )
    p.add_argument(
        "--chrom-prefix",
        choices=["auto", "chr", "nochr"],
        default="auto",
        help="Output chromosome naming: auto (ranking BAM style), chr, or nochr",
    )
    p.add_argument(
        "--stitch",
        type=int,
        default=12500,
        help="Maximum distance for stitching peaks (bp, default 12500)",
    )
    p.add_argument(
        "--tss",
        type=int,
        default=0,
        help="TSS exclusion window (bp). 0 disables TSS exclusion (default 0)",
    )
    p.add_argument("--extension", type=int, default=200, help="Read extension (bp, default 200)")
    p.add_argument("--floor", type=int, default=1, help="Coverage floor (bases with coverage <= floor are ignored; default 1)")
    p.add_argument("--no-rpm", action="store_true", help="Do not normalise to reads per million")
    p.add_argument(
        "--gene-id",
        choices=["refseq", "symbol"],
        default="refseq",
        help="Gene identifier in REGION_TO_GENE (default refseq, matching ROSE_main's -r TRUE)",
    )
    p.add_argument("--keep-y", action="store_true", help="Keep chromosome Y (dropped by default, as in ROSE)")
    p.add_argument(
        "--allow-contig-length-mismatch",
        action="store_true",
        help="Continue even when BAM contig lengths disagree (only for known-compatible files)",
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="astra",
        description="ASTRA: Algorithm for Super-Regulatory Elements Through Rank-based Assignment",
    )
    parser.add_argument("--version", action="version", version=f"ASTRA {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    # "main" is the ROSE2 convention and is kept as a drop-in alias.
    run = sub.add_parser("run", aliases=["main"], help="Run the full ROSE pipeline")
    _add_common(run)
    run.add_argument("-o", "--out", required=True, help="Output directory")
    run.add_argument("--threads", type=int, default=1, help="Parallel workers for BAM quantification (default 1)")
    run.add_argument("--force", action="store_true", help="Allow a non-empty output directory")
    run.add_argument(
        "--mode",
        choices=["rose", "calibrated"],
        default="rose",
        help="rose: exact ROSE cutoff (default); calibrated: control-aware Bayesian "
             "rank-curve local FDR (requires --control)",
    )
    run.add_argument(
        "--fdr-threshold",
        type=float,
        default=0.05,
        help="Local-FDR threshold for calibrated calls (default 0.05)",
    )
    run.add_argument(
        "--element-type",
        choices=["enhancer", "silencer", "custom"],
        default="enhancer",
        help="Element label used in the manifest; the rank/cutoff algorithm is mark-agnostic",
    )
    run.add_argument(
        "--mark",
        default="",
        help="Optional mark label recorded in the manifest (e.g. H3K27ac, H3K4me3, H3K27me3)",
    )

    check = sub.add_parser("check", help="Validate inputs and chromosome naming without running")
    _add_common(check)
    return parser


def _config_from_args(args) -> RunConfig:
    if not args.annotation and not args.genome:
        raise ValueError("Provide --genome (e.g. hg38) or --annotation /path/to/refseq.ucsc")
    if args.stitch < 0:
        raise ValueError("--stitch must be >= 0")
    if args.tss < 0:
        raise ValueError("--tss must be >= 0")
    if args.extension < 0:
        raise ValueError("--extension must be >= 0")
    if args.floor < 0:
        raise ValueError("--floor must be >= 0")
    mode = getattr(args, "mode", "rose")
    fdr_threshold = float(getattr(args, "fdr_threshold", 0.05))
    if not (0.0 < fdr_threshold < 1.0):
        raise ValueError("--fdr-threshold must be between 0 and 1")
    if mode == "calibrated" and not args.control:
        raise ValueError("--mode calibrated requires --control")
    return RunConfig(
        input=args.input,
        rankby=args.rankby,
        out=getattr(args, "out", ""),
        genome=args.genome,
        annotation=args.annotation,
        annotation_dir=args.annotation_dir,
        control=args.control,
        bams=args.bams,
        stitch=args.stitch,
        tss=args.tss,
        extension=args.extension,
        floor=args.floor,
        no_rpm=args.no_rpm,
        gene_id=args.gene_id,
        chrom_prefix=args.chrom_prefix,
        keep_y=args.keep_y,
        threads=int(getattr(args, "threads", 1) or 1),
        force=bool(getattr(args, "force", False)),
        allow_length_mismatch=args.allow_contig_length_mismatch,
        input_format=args.input_format,
        annotation_format=args.annotation_format,
        exclude_chroms=args.exclude_chroms,
        mode=mode,
        fdr_threshold=fdr_threshold,
        element_type=getattr(args, "element_type", "enhancer"),
        mark=getattr(args, "mark", ""),
    )


def _check_out_dir(out_arg: str, force: bool) -> Path:
    out = Path(out_arg).expanduser()
    if out.exists():
        if not out.is_dir():
            raise ValueError(f"Output path exists and is not a directory: {out}")
        if any(out.iterdir()) and not force:
            raise ValueError(
                f"Output directory is not empty: {out}\n"
                "Use a new directory or pass --force to overwrite existing ASTRA outputs."
            )
    else:
        out.mkdir(parents=True, exist_ok=True)
    return out.resolve()


def main(argv: Optional[list] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if getattr(args, "threads", 1) < 1:
        parser.error("--threads must be >= 1")
    if args.annotation and args.genome:
        # Explicit annotation wins; nothing else to do here.
        pass

    try:
        config = _config_from_args(args)

        if args.command == "check":
            _setup_logging()
            prepared = prepare(config)
            log_check(prepared)
            return 0

        out = _check_out_dir(args.out, args.force)
        stem = input_stem(args.input)
        _setup_logging(out / f"{stem}.astra.log")
        logger.info("ASTRA %s | command: %s", __version__, " ".join(sys.argv))
        if args.annotation and args.genome:
            logger.warning("Both --genome and --annotation were given; using --annotation")
        prepared = prepare(config)
        run_pipeline(prepared, str(out))
        return 0
    except (ValueError, FileNotFoundError, GenomeError, AnnotationError, PeakError, QuantifyError) as exc:
        logging.getLogger("astra").error("%s", exc)
        return 1
    except Exception:
        logging.getLogger("astra").exception("Unexpected error")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
