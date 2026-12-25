"""Fast reimplementation of ROSE_geneMapper.py."""

from __future__ import annotations

from collections import defaultdict
from typing import Dict, List, Sequence, Tuple

from .annotation import Annotation
from .models import OutputRegion


def map_genes(
    regions: Sequence[OutputRegion],
    annotation: Annotation,
    by_refseq: bool = True,
    proximal_window: int = 50_000,
    distal_window: int = 50_000_000,
) -> Tuple[List[List[str]], List[List[str]]]:
    """Map enhancers to genes.

    Returns ``(region_to_gene_rows, gene_to_region_rows)`` including headers,
    in the same format as ROSE_geneMapper.py (``-r TRUE`` gives RefSeq IDs in
    the region-to-gene table, matching the legacy ROSE_main call).
    """
    header_r2g = [
        "REGION_ID",
        "CHROM",
        "START",
        "STOP",
        "NUM_LOCI",
        "CONSTITUENT_SIZE",
        "OVERLAP_GENES",
        "PROXIMAL_GENES",
        "CLOSEST_GENE",
        "stitchedPeakRank",
        "isSuper",
    ]
    header_g2r = ["GENE_NAME", "REFSEQ_ID", "PROXIMAL_STITCHED_PEAKS"]
    r2g: List[List[str]] = [header_r2g]
    g2r: List[List[str]] = [header_g2r]

    gene_to_enh: Dict[str, Dict[str, List[str]]] = {
        "overlapping": defaultdict(list),
        "proximal": defaultdict(list),
    }
    overall: List[str] = []
    seen_overall = set()

    for reg in regions:
        token = reg.token
        start, end = reg.start, reg.end
        overlap = annotation.overlapping_genes(token, start, end)
        overlap_set = set(overlap)
        prox_all = annotation.proximal_genes(token, start, end, proximal_window)
        prox = [g for g in prox_all if g not in overlap_set]

        # Closest gene: overlapping + proximal + all TSS within distal_window,
        # then minimum distance to the TSS used by ROSE (first TSS per
        # transcript name).
        cands: List[str] = []
        seen_cand = set()
        for g in overlap + prox:
            if g not in seen_cand:
                seen_cand.add(g)
                cands.append(g)
        center = (start + end) / 2.0
        nearest = annotation.nearest_tss_in_range(
            token, center, start - distal_window, end + distal_window
        )
        if nearest is not None and nearest.gene_id not in seen_cand:
            seen_cand.add(nearest.gene_id)
            cands.append(nearest.gene_id)

        closest_id = ""
        if cands:
            best = None
            best_dist = None
            for gid in cands:
                tss = annotation.gene_tss_all.get(gid)
                if tss is None:
                    continue
                d = abs(center - tss.pos)
                if best is None or d < best_dist:
                    best = gid
                    best_dist = d
            closest_id = best or ""

        def gene_label(gid: str) -> str:
            return gid if by_refseq else annotation.gene_names.get(gid, gid)

        overlap_out = [gene_label(g) for g in overlap]
        prox_out = [gene_label(g) for g in prox]
        # In common-name mode, different RefSeq IDs can share a symbol.
        def uniq(seq: Sequence[str]) -> List[str]:
            out: List[str] = []
            seen = set()
            for x in seq:
                if x not in seen:
                    seen.add(x)
                    out.append(x)
            return out

        overlap_out = uniq(overlap_out)
        prox_out = uniq(prox_out)
        closest_out = (
            closest_id if by_refseq or not closest_id
            else annotation.gene_names.get(closest_id, closest_id)
        )

        enhancer_str = f"{reg.chrom}:{start}-{end}"
        for gid in overlap:
            gene_to_enh["overlapping"][gid].append(enhancer_str)
        for gid in prox:
            gene_to_enh["proximal"][gid].append(enhancer_str)
        for gid in overlap + prox:
            if gid not in seen_overall:
                seen_overall.add(gid)
                overall.append(gid)

        r2g.append(
            [
                reg.id,
                reg.chrom,
                str(start),
                str(end),
                str(reg.count),
                str(reg.constituent_size),
                ",".join(overlap_out),
                ",".join(prox_out),
                closest_out,
                str(reg.rank),
                "1" if reg.is_super else "0",
            ]
        )

    # Sort genes by symbol (stable), then keep the first RefSeq ID per symbol.
    order = sorted(range(len(overall)), key=lambda i: annotation.gene_names.get(overall[i], overall[i]))
    used_names = set()
    for i in order:
        gid = overall[i]
        gname = annotation.gene_names.get(gid, gid)
        if gname in used_names:
            continue
        used_names.add(gname)
        enhancers = gene_to_enh["proximal"].get(gid, []) + gene_to_enh["overlapping"].get(gid, [])
        g2r.append([gname, gid, ",".join(enhancers)])
    return r2g, g2r
