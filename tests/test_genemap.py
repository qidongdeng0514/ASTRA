from __future__ import annotations

from astra.annotation import load_annotation
from astra.genemap import map_genes
from astra.genome import build_naming, load_bams
from astra.models import OutputRegion


def _setup(tiny_bam, annotation_file):
    naming = build_naming(load_bams([tiny_bam]))
    ann = load_annotation(annotation_file, naming.target_tokens)
    regions = [
        OutputRegion("R1", "1", "chr1", 100, 200, 1, 101, [1.0], 1, True),
        OutputRegion("R2", "1", "chr1", 950, 960, 1, 11, [0.5], 2, False),
    ]
    return ann, regions


def test_gene_mapping_refseq(tiny_bam, annotation_file):
    ann, regions = _setup(tiny_bam, annotation_file)
    r2g, g2r = map_genes(regions, ann, by_refseq=True)
    assert r2g[0][:6] + r2g[0][-2:] == [
        "REGION_ID", "CHROM", "START", "STOP", "NUM_LOCI", "CONSTITUENT_SIZE",
        "stitchedPeakRank", "isSuper",
    ]
    assert r2g[1] == [
        "R1", "chr1", "100", "200", "1", "101",
        "NM_1", "NM_3,NM_2", "NM_1", "1", "1",
    ]
    assert r2g[2] == [
        "R2", "chr1", "950", "960", "1", "11",
        "NM_3", "NM_1,NM_2", "NM_3", "2", "0",
    ]
    assert g2r[0] == ["GENE_NAME", "REFSEQ_ID", "PROXIMAL_STITCHED_PEAKS"]
    assert g2r[1] == ["GENE1", "NM_1", "chr1:950-960,chr1:100-200"]
    assert g2r[2] == ["GENE2", "NM_2", "chr1:100-200,chr1:950-960"]
    assert g2r[3] == ["GENE3", "NM_3", "chr1:100-200,chr1:950-960"]


def test_gene_mapping_symbols(tiny_bam, annotation_file):
    ann, regions = _setup(tiny_bam, annotation_file)
    r2g, _ = map_genes(regions, ann, by_refseq=False)
    assert r2g[1][6:9] == ["GENE1", "GENE3,GENE2", "GENE1"]
    assert r2g[2][6:9] == ["GENE3", "GENE1,GENE2", "GENE3"]
