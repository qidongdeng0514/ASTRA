"""Reference-bundle helpers: Ensembl GTF -> ROSE-compatible annotation."""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Dict, Optional, Sequence, Tuple

from .annotation import parse_gtf_records
from .genome import contig_key

REFGENE_HEADER = [
    "bin", "name", "chrom", "strand", "txStart", "txEnd", "cdsStart", "cdsEnd",
    "exonCount", "exonStarts", "exonEnds", "score", "name2", "cdsStartStat",
    "cdsEndStat", "exonFrames",
]


def _token_set(chromosomes: Optional[Sequence[str]]) -> Optional[set]:
    if chromosomes is None:
        return None
    return {contig_key(c) for c in chromosomes}


def convert_gtf_to_refseq(
    gtf_path: str,
    out_path: str,
    chromosomes: Optional[Sequence[str]] = None,
) -> Dict[str, object]:
    """Convert an Ensembl GTF to a UCSC-refGene-like table for ASTRA.

    Coordinates are converted to the UCSC 0-based half-open convention
    (``start - 1``, ``end``) and only the requested chromosomes are kept.
    """
    gtf = Path(gtf_path)
    out = Path(out_path)
    records, exons_by_tx, stats = parse_gtf_records(
        gtf, target_tokens=_token_set(chromosomes), collect_exons=True
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".tmp")
    chrom_counts = Counter()
    genes = set()
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(REFGENE_HEADER) + "\n")
        for rec in records:
            exons = sorted(exons_by_tx.get(rec.transcript_id, []))
            exon_count = len(exons)
            if exons:
                starts = "".join(f"{s}," for s, _ in exons)
                ends = "".join(f"{e}," for _, e in exons)
                frames = "-1," * exon_count
            else:
                starts = ends = frames = ""
            row = [
                0,
                rec.transcript_id,
                rec.chrom_raw,
                rec.strand,
                rec.start,
                rec.end,
                0,
                0,
                exon_count,
                starts,
                ends,
                0,
                rec.gene_name,
                "unk",
                "unk",
                frames,
            ]
            fh.write("\t".join(str(x) for x in row) + "\n")
            chrom_counts[rec.chrom] += 1
            genes.add(rec.gene_name)
    tmp.replace(out)
    return {
        "transcripts": len(records),
        "genes": len(genes),
        "chromosomes": dict(chrom_counts),
        "source_gtf": str(gtf),
        "gtf_stats": stats,
    }
