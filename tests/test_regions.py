from __future__ import annotations

from pathlib import Path

import pytest

from astra.annotation import load_annotation
from astra.genome import build_naming, load_bams
from astra.regions import (
    PeakRegion,
    StitchedRegion,
    compute_constituent_sizes,
    drop_y_regions,
    parse_peaks,
    remove_promoter_peaks,
    stitch_regions,
)

from .helpers import write_bam


def _naming(tmp_path):
    bam = tmp_path / "ref.bam"
    write_bam(bam, [("chr1", 1000)], [("chr1", 100, 0, 50, None)])
    return build_naming(load_bams([str(bam)]), style="chr")


def test_parse_bed_aliases_filters_and_duplicates(tmp_path):
    naming = _naming(tmp_path)
    bed = tmp_path / "peaks.bed"
    bed.write_text(
        "# comment\n"
        "1\t100\t200\tp1\n"
        "1\t100\t200\tp2\n"
        "1\t600\t700\tp3\n"
        "chr2\t100\t200\tp4\n"
        "1\t900\t1100\tp5\n"
        "1\t500\t500\tp6\n",
        encoding="utf-8",
    )
    peaks, stats = parse_peaks(str(bed), naming)
    assert [p.id for p in peaks] == ["p1", "p3"]
    assert stats["total_rows"] == 6
    assert stats["kept"] == 2
    assert stats["dropped_duplicate"] == 1
    assert stats["dropped_unknown_contig"] == 1
    assert stats["dropped_invalid_coord"] == 1
    assert stats["dropped_out_of_bounds"] == 1
    assert peaks[0].chrom == "1"


def test_parse_bed3_generates_ids(tmp_path):
    naming = _naming(tmp_path)
    bed = tmp_path / "peaks3.bed"
    bed.write_text("1\t100\t200\n1\t300\t400\n", encoding="utf-8")
    peaks, _ = parse_peaks(str(bed), naming)
    assert [p.id for p in peaks] == ["region_1", "region_2"]


def test_parse_gff(tmp_path):
    naming = _naming(tmp_path)
    gff = tmp_path / "peaks.gff"
    gff.write_text("chr1\tpeakA\t.\t100\t200\t.\t+\t.\tpeakA\n", encoding="utf-8")
    peaks, _ = parse_peaks(str(gff), naming)
    assert len(peaks) == 1
    assert peaks[0].id == "peakA"
    assert peaks[0].strand == "+"


def _peak(i, start, end, strand="."):
    return PeakRegion(id=f"p{i}", chrom="1", start=start, end=end, strand=strand, source_index=i)


def test_stitch_window_and_ids():
    peaks = [_peak(0, 100, 200), _peak(1, 200, 250), _peak(2, 500, 600)]
    clusters = stitch_regions(peaks, stitch_window=100)
    assert len(clusters) == 2
    first = clusters[0]
    assert (first.start, first.end, first.count) == (100, 250, 2)
    assert first.id == "2_p0_lociStitched"
    assert first.strand == "."
    second = clusters[1]
    assert (second.start, second.end, second.count) == (500, 600, 1)
    assert second.id == "1_p2_lociStitched"


def test_stitch_adjacent_with_zero_window():
    peaks = [_peak(0, 100, 200), _peak(1, 200, 250), _peak(2, 251, 300)]
    clusters = stitch_regions(peaks, stitch_window=0)
    # First two overlap at coordinate 200; 251 is one base after the end.
    assert len(clusters) == 2
    assert clusters[0].count == 2
    assert clusters[1].count == 1


def test_remove_promoter_peaks(tmp_path, annotation_file):
    naming = _naming(tmp_path)
    ann = load_annotation(annotation_file, naming.target_tokens)
    peaks = [
        _peak(0, 110, 150),  # inside GENE1 TSS 100 +/-100
        _peak(1, 250, 280),  # distal
        _peak(2, 520, 560),  # inside GENE2 TSS 600 +/-100
        _peak(3, 950, 980),  # inside GENE3 TSS 900 +/-100
    ]
    kept, removed = remove_promoter_peaks(peaks, ann, tss_window=100)
    assert removed == 3
    assert [p.id for p in kept] == ["p1"]


def test_constituent_size_uses_original_overlaps():
    region = StitchedRegion(
        id="2_p0_lociStitched",
        chrom="1",
        start=100,
        end=350,
        strand=".",
        count=2,
        seed_source_index=0,
        constituents=[],
    )
    originals = [_peak(0, 100, 200), _peak(1, 250, 350), _peak(2, 300, 320), _peak(3, 900, 950)]
    sizes = compute_constituent_sizes([region], originals)
    # Inclusive locus lengths: 101 + 101 + 21
    assert sizes == [223]


def test_drop_y():
    regions = [
        StitchedRegion("a", "1", 1, 2, ".", 1, 0),
        StitchedRegion("b", "Y", 1, 2, ".", 1, 1),
    ]
    kept, removed = drop_y_regions(regions)
    assert [r.chrom for r in kept] == ["1"]
    assert removed == 1
