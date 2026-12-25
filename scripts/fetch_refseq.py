#!/usr/bin/env python3
"""Download UCSC refGene tables as ASTRA annotations.

Example:
    python scripts/fetch_refseq.py hg38 hg19 mm10 mm39

Data are downloaded from https://hgdownload.soe.ucsc.edu/goldenPath/<genome>/database/refGene.txt.gz
UCSC data are subject to UCSC's own usage terms; ASTRA does not redistribute
them.
"""

from __future__ import annotations

import argparse
import gzip
import sys
import urllib.request
from pathlib import Path

HEADER = (
    "#bin\tname\tchrom\tstrand\ttxStart\ttxEnd\tcdsStart\tcdsEnd\texonCount\t"
    "exonStarts\texonEnds\tscore\tname2\tcdsStartStat\tcdsEndStat\texonFrames\n"
)


def fetch(genome: str, out_dir: Path, force: bool = False) -> Path:
    genome = genome.strip().lower()
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / f"{genome}_refseq.ucsc"
    if out.exists() and not force:
        print(f"skip (exists): {out}")
        return out
    url = f"https://hgdownload.soe.ucsc.edu/goldenPath/{genome}/database/refGene.txt.gz"
    print(f"downloading {url}")
    with urllib.request.urlopen(url, timeout=120) as resp:
        data = resp.read()
    text = gzip.decompress(data).decode("utf-8", errors="replace")
    first = text.splitlines()[0] if text else ""
    if not (first.startswith("#") or ("chrom" in first.lower() and "txstart" in first.lower())):
        text = HEADER + text
    tmp = out.with_suffix(out.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    tmp.replace(out)
    print(f"wrote {out}")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("genomes", nargs="+", help="UCSC genome names, e.g. hg38 mm10 mm39")
    ap.add_argument(
        "--out-dir",
        default=str(Path(__file__).resolve().parents[1] / "annotations"),
        help="destination directory (default: <repo>/annotations)",
    )
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args(argv)
    for g in args.genomes:
        try:
            fetch(g, Path(args.out_dir), args.force)
        except Exception as exc:
            print(f"ERROR fetching {g}: {exc}", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
