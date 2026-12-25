from __future__ import annotations

import pytest

from astra.genome import (
    GenomeError,
    build_naming,
    contig_key,
    load_bams,
)

from .helpers import write_bam


def test_contig_key_aliases():
    assert contig_key("chr1") == "1"
    assert contig_key("1") == "1"
    assert contig_key("Chr1") == "1"
    assert contig_key("chrM") == "M"
    assert contig_key("MT") == "M"
    assert contig_key("chrMT") == "M"
    assert contig_key("chrX") == "X"
    assert contig_key("chrUn_gl000220") == "UN_GL000220"


def test_build_naming_merges_chr_styles(tmp_path):
    bam_chr = tmp_path / "treat.bam"
    bam_nochr = tmp_path / "control.bam"
    write_bam(bam_chr, [("chr1", 1000)], [("chr1", 100, 0, 50, None)])
    write_bam(bam_nochr, [("1", 1000)], [("1", 100, 0, 50, None)])
    bams = load_bams([str(bam_chr), str(bam_nochr)])
    naming = build_naming(bams, style="auto")
    assert naming.target_tokens == ["1"]
    assert naming.display_for("1") == "chr1"
    assert naming.aliases_for(0, "1") == ["chr1"]
    assert naming.aliases_for(1, "1") == ["1"]
    assert "=chr" in naming.style_summary()
    assert "no-chr" in naming.style_summary()

    chr_naming = build_naming(bams, style="chr")
    assert chr_naming.display_for("1") == "chr1"
    no_chr_naming = build_naming(bams, style="nochr")
    assert no_chr_naming.display_for("1") == "1"


def test_build_naming_length_mismatch(tmp_path):
    bam1 = tmp_path / "treat.bam"
    bam2 = tmp_path / "control.bam"
    write_bam(bam1, [("chr1", 1000)], [("chr1", 100, 0, 50, None)])
    write_bam(bam2, [("1", 900)], [("1", 100, 0, 50, None)])
    with pytest.raises(GenomeError):
        build_naming(load_bams([str(bam1), str(bam2)]))


def test_duplicate_bam_basenames_rejected(tmp_path):
    d1 = tmp_path / "a"
    d2 = tmp_path / "b"
    d1.mkdir()
    d2.mkdir()
    b1 = d1 / "sample.bam"
    b2 = d2 / "sample.bam"
    write_bam(b1, [("chr1", 1000)], [("chr1", 100, 0, 50, None)])
    write_bam(b2, [("chr1", 1000)], [("chr1", 100, 0, 50, None)])
    with pytest.raises(GenomeError):
        load_bams([str(b1), str(b2)])
