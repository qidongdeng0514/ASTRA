#!/usr/bin/env python3
"""Prepare an ASTRA reference bundle for a built-in species.

Examples:
  # Convert an existing filtered GTF and record existing genome/index paths
  python scripts/prepare_reference.py --species pig \
    --gtf /path/Sus_scrofa.Sscrofa11.1.116.chr.gtf \
    --fasta /path/Sus_scrofa_1_18_XYMT.fa \
    --hisat2-index /path/hisat2_index --bowtie2-index /path/bowtie2_index \
    --out-dir /path/astra_references/pig

  # Download only a GTF (e.g. sheep annotation) and convert it
  python scripts/prepare_reference.py --species sheep --download gtf \
    --out-dir /path/astra_references/sheep

  # Full download, canonical-chromosome filtering and index building
  python scripts/prepare_reference.py --species sheep --download both --filter \
    --build-indexes --threads 30 --out-dir /path/astra_references/sheep
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request
from pathlib import Path
from typing import Iterable, Optional, Sequence, Set, Tuple

REPO_SRC = Path(__file__).resolve().parents[1] / "src"
if str(REPO_SRC) not in sys.path:
    sys.path.insert(0, str(REPO_SRC))

from astra import __version__  # noqa: E402
from astra.genome import contig_key  # noqa: E402
from astra.reference import convert_gtf_to_refseq  # noqa: E402
from astra.species import Species, get_species  # noqa: E402


def _open_maybe_gz(path: Path):
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def download(url: str, dest: Path, force: bool = False) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and not force:
        print(f"skip (exists): {dest}")
        return dest
    tmp = dest.with_name(dest.name + ".part")
    print(f"downloading {url}")
    with urllib.request.urlopen(url, timeout=180) as resp, open(tmp, "wb") as out:
        while True:
            chunk = resp.read(1024 * 1024)
            if not chunk:
                break
            out.write(chunk)
    tmp.replace(dest)
    print(f"wrote {dest}")
    return dest


def filter_fasta(src: Path, dest: Path, tokens: Set[str]) -> int:
    dest.parent.mkdir(parents=True, exist_ok=True)
    kept = 0
    writing = False
    with _open_maybe_gz(src) as fin, open(dest, "w", encoding="utf-8", newline="\n") as fout:
        for line in fin:
            if line.startswith(">"):
                name = line[1:].split()[0] if line[1:].strip() else ""
                writing = contig_key(name) in tokens
                if writing:
                    kept += 1
                    fout.write(line)
            elif writing:
                fout.write(line)
    return kept


def filter_gtf(src: Path, dest: Path, tokens: Set[str]) -> int:
    dest.parent.mkdir(parents=True, exist_ok=True)
    kept = 0
    with _open_maybe_gz(src) as fin, open(dest, "w", encoding="utf-8", newline="\n") as fout:
        for line in fin:
            if line.startswith("#"):
                fout.write(line)
                continue
            fields = line.split("\t", 2)
            if len(fields) >= 2 and contig_key(fields[0]) in tokens:
                fout.write(line)
                kept += 1
    return kept


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _link(target: Path, source: Optional[Path], no_symlinks: bool) -> None:
    if no_symlinks or source is None:
        return
    source = source.resolve()
    if target.exists() or target.is_symlink():
        return
    try:
        if target.resolve() == source:
            return
    except OSError:
        pass
    target.symlink_to(source, target_is_directory=source.is_dir())


def _size(path: Optional[Path]) -> Optional[int]:
    try:
        return path.stat().st_size if path and path.exists() else None
    except OSError:
        return None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", required=True, help="pig, cow, sheep or rat (or an alias/assembly)")
    ap.add_argument("--out-dir", required=True, help="reference bundle directory")
    ap.add_argument("--gtf", default=None, help="existing GTF (plain or .gz)")
    ap.add_argument("--fasta", default=None, help="existing genome FASTA (filtered or raw, plain or .gz)")
    ap.add_argument("--chromosomes", default=None, help="comma-separated classic chromosomes (default: species list)")
    ap.add_argument("--download", choices=["none", "gtf", "fasta", "both"], default="none")
    ap.add_argument("--filter", action="store_true", help="write FASTA/GTF filtered to the classic chromosomes")
    ap.add_argument("--hisat2-index", default=None, help="existing hisat2 index directory")
    ap.add_argument("--bowtie2-index", default=None, help="existing bowtie2 index directory")
    ap.add_argument("--build-indexes", action="store_true", help="build hisat2/bowtie2 indexes from --fasta")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--force", action="store_true", help="re-download/reconvert existing files")
    ap.add_argument("--no-symlinks", action="store_true", help="do not create genome.fa/annotation.gtf/index symlinks")
    args = ap.parse_args(argv)

    try:
        sp = get_species(args.species)
    except KeyError as exc:
        ap.error(str(exc))
        return 2
    out = Path(args.out_dir).expanduser().resolve()
    out.mkdir(parents=True, exist_ok=True)
    chromosomes = (
        [x.strip() for x in args.chromosomes.split(",") if x.strip()]
        if args.chromosomes
        else list(sp.chromosomes)
    )
    tokens = {contig_key(c) for c in chromosomes}
    source_dir = out / "source"
    downloads = {"none": set(), "gtf": {"gtf"}, "fasta": {"fasta"}, "both": {"gtf", "fasta"}}[args.download]

    gtf = Path(args.gtf).expanduser() if args.gtf else None
    fasta = Path(args.fasta).expanduser() if args.fasta else None
    source_gtf = gtf
    source_fasta = fasta
    if gtf is None and "gtf" in downloads:
        gtf = download(sp.gtf_url(), source_dir / sp.gtf_filename, args.force)
        source_gtf = gtf
    if fasta is None and "fasta" in downloads:
        fasta = download(sp.fasta_url(), source_dir / sp.fasta_filename, args.force)
        source_fasta = fasta
    if gtf is None:
        ap.error("An annotation GTF is required: pass --gtf or --download gtf/both")
        return 2
    if not gtf.is_file():
        ap.error(f"GTF not found: {gtf}")
        return 2
    if fasta is not None and not fasta.is_file():
        ap.error(f"FASTA not found: {fasta}")
        return 2

    annotation_gtf = gtf
    annotation_fasta = fasta
    if args.filter:
        annotation_gtf = out / f"{sp.key}_annotation.gtf"
        print(f"filtering GTF -> {annotation_gtf}")
        filter_gtf(gtf, annotation_gtf, tokens)
        if fasta is not None:
            annotation_fasta = out / f"{sp.key}_genome.fa"
            print(f"filtering FASTA -> {annotation_fasta}")
            filter_fasta(fasta, annotation_fasta, tokens)

    annotation = out / sp.annotation_filename
    if args.force or not annotation.exists():
        print(f"converting GTF -> {annotation}")
        conv = convert_gtf_to_refseq(str(annotation_gtf), str(annotation), chromosomes=chromosomes)
    else:
        print(f"skip conversion (exists): {annotation}")
        conv = {"transcripts": None, "genes": None, "chromosomes": None}

    hisat2 = Path(args.hisat2_index).expanduser().resolve() if args.hisat2_index else None
    bowtie2 = Path(args.bowtie2_index).expanduser().resolve() if args.bowtie2_index else None
    if args.build_indexes:
        if annotation_fasta is None:
            ap.error("--build-indexes requires a FASTA (--fasta or --download fasta/both)")
            return 2
        for tool in ("hisat2-build", "bowtie2-build"):
            if shutil.which(tool) is None:
                ap.error(f"{tool} not found on PATH")
                return 2
        hisat2 = out / "hisat2_index"
        bowtie2 = out / "bowtie2_index"
        hisat2.mkdir(parents=True, exist_ok=True)
        bowtie2.mkdir(parents=True, exist_ok=True)
        prefix = annotation_fasta.stem
        if args.force or not list(hisat2.glob("*.ht2")):
            print("building hisat2 index ...")
            subprocess.run(
                ["hisat2-build", "-p", str(args.threads), str(annotation_fasta), str(hisat2 / prefix)],
                check=True,
            )
        if args.force or not list(bowtie2.glob("*.bt2")):
            print("building bowtie2 index ...")
            subprocess.run(
                ["bowtie2-build", "--threads", str(args.threads), str(annotation_fasta), str(bowtie2 / prefix)],
                check=True,
            )

    _link(out / "genome.fa", annotation_fasta, args.no_symlinks)
    _link(out / "annotation.gtf", annotation_gtf, args.no_symlinks)
    _link(out / "hisat2_index", hisat2, args.no_symlinks)
    _link(out / "bowtie2_index", bowtie2, args.no_symlinks)

    manifest = {
        "tool": "ASTRA",
        "astra_version": __version__,
        "created": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "species": {
            "key": sp.key,
            "common_name": sp.common_name,
            "scientific_name": sp.scientific_name,
            "assembly": sp.assembly,
            "ensembl_species": sp.ensembl_species,
            "ensembl_release": sp.ensembl_release,
        },
        "parameters": {
            "chromosomes": chromosomes,
            "download": args.download,
            "filter": args.filter,
            "build_indexes": args.build_indexes,
            "threads": args.threads,
        },
        "urls": {
            "fasta": sp.fasta_url(),
            "gtf": sp.gtf_url(),
        },
        "files": {
            "source_gtf": str(source_gtf) if source_gtf else None,
            "annotation_gtf": str(annotation_gtf),
            "source_fasta": str(source_fasta) if source_fasta else None,
            "annotation_fasta": str(annotation_fasta) if annotation_fasta else None,
            "annotation": str(annotation),
            "hisat2_index": str(hisat2) if hisat2 else None,
            "bowtie2_index": str(bowtie2) if bowtie2 else None,
        },
        "sizes": {
            "annotation": _size(annotation),
            "genome_fasta": _size(annotation_fasta),
            "gtf": _size(annotation_gtf),
        },
        "annotation": {
            "sha256": _sha256(annotation),
            "transcripts": conv.get("transcripts"),
            "genes": conv.get("genes"),
            "chromosomes": conv.get("chromosomes"),
        },
        "usage": {
            "annotation": f"astra run -g {sp.key} ...",
            "note": "Place or symlink the annotation into the ASTRA annotations/ directory, or pass --annotation.",
        },
    }
    manifest_path = out / "manifest.json"
    with open(manifest_path, "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2, ensure_ascii=False)
        fh.write("\n")
    print(f"wrote {manifest_path}")
    print(json.dumps(manifest["annotation"], indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
