from __future__ import annotations

import pytest

try:
    from .helpers import write_annotation, write_bam
except ImportError:  # pytest root import
    from helpers import write_annotation, write_bam


@pytest.fixture
def tiny_bam(tmp_path):
    bam = tmp_path / "tiny.bam"
    write_bam(
        bam,
        [("chr1", 1000)],
        [
            ("chr1", 100, 0, 50, None),
            ("chr1", 500, 16, 50, None),
        ],
    )
    return str(bam)


@pytest.fixture
def annotation_file(tmp_path):
    p = tmp_path / "test_refseq.ucsc"
    write_annotation(
        p,
        [
            ("NM_1", "chr1", "+", 100, 300, "GENE1"),
            ("NM_2", "chr1", "-", 500, 600, "GENE2"),
            ("NM_3", "chr1", "+", 900, 1000, "GENE3"),
        ],
    )
    return str(p)
