from __future__ import annotations

import pytest

from astra.genome import build_naming, load_bams
from astra.quantify import _coverage_task, coverage_dtype, quantify_bams
from astra.regions import StitchedRegion

from .helpers import write_bam


def _region(start=100, end=400):
    return StitchedRegion(
        id="r1",
        chrom="1",
        start=start,
        end=end,
        strand=".",
        count=1,
        seed_source_index=0,
    )


def test_coverage_dtype_memory_guard():
    import numpy as np

    assert coverage_dtype(1_000_000) == np.int32
    assert coverage_dtype(3_000_000_000) == np.int64


def test_coverage_extension_floor_and_reverse_strand(tiny_bam):
    # read1: POS 101, 50 bp, forward -> covers 101..351
    # read2: POS 501, 50 bp, reverse -> covers 301..551
    args0 = (tiny_bam, ["chr1"], 1000, [(0, 100, 400)], 200, 0, 10)
    assert _coverage_task(args0) == [(0, 350)]
    args1 = (tiny_bam, ["chr1"], 1000, [(0, 100, 400)], 200, 1, 10)
    assert _coverage_task(args1) == [(0, 102)]
    # Region 300..400 tests the reverse read's leftward extension.
    args2 = (tiny_bam, ["chr1"], 1000, [(0, 300, 400)], 200, 0, 10)
    assert _coverage_task(args2) == [(0, 150)]


def test_quantify_bams_signal_rounding(tiny_bam):
    naming = build_naming(load_bams([tiny_bam]))
    res = quantify_bams(
        naming,
        [tiny_bam],
        [_region()],
        extension=200,
        floor=1,
        no_rpm=True,
        threads=1,
    )
    assert res.coverage_sums == [[102]]
    # density = round(102/300, 4) = 0.34; signal = 0.34 * 300 (raw float)
    assert res.signals[0][0] == pytest.approx(102.0)
    assert res.mmr == [1.0]


def test_spliced_read_is_skipped(tmp_path):
    bam = tmp_path / "spliced.bam"
    write_bam(
        bam,
        [("chr1", 1000)],
        [("chr1", 100, 0, 50, [(0, 20), (3, 100), (0, 30)])],
    )
    args = (str(bam), ["chr1"], 1000, [(0, 100, 400)], 200, 0, 10)
    assert _coverage_task(args) == [(0, 0)]


def test_search_window_excludes_softclip_overhang(tmp_path):
    # 7M2I46M: query length 55, reference span 53.
    # Forward read: POS 101, alignment 101..153, pseudo coverage 101..356.
    # Region 355..400: the read reaches base 356 only because of the 2-bp
    # insertion; ROSE's samtools fetch (search 155..600) excludes it.
    bam = tmp_path / "insertion.bam"
    write_bam(
        bam,
        [("chr1", 1000)],
        [("chr1", 100, 0, 55, [(0, 7), (1, 2), (0, 46)])],
    )
    args = (str(bam), ["chr1"], 1000, [(0, 355, 400)], 200, 0, 10)
    assert _coverage_task(args) == [(0, 0)]


def test_region_near_contig_start_has_coverage(tmp_path):
    # Old ROSE passed a negative search start (5-200=-195) to samtools view and
    # got zero reads.  The genome-wide pass is not affected.
    bam = tmp_path / "near_start.bam"
    write_bam(
        bam,
        [("chr1", 1000)],
        [("chr1", 10, 0, 50, None)],
    )
    args = (str(bam), ["chr1"], 1000, [(0, 5, 400)], 200, 0, 10)
    # Read POS 11, 50 bp, extension 200 -> covers 11..261 (251 bases).
    # Interior 6..399 contains all of them.
    assert _coverage_task(args) == [(0, 251)]


def test_search_window_reverse_extra_only_without_extension(tmp_path):
    # Reverse read at POS 201 extends over 201..256 (no extension), but the
    # alignment ends at 253.  Region 255..300 is not within the alignment
    # search interval, so ROSE excludes the base at 256.
    bam = tmp_path / "rev_insertion.bam"
    write_bam(
        bam,
        [("chr1", 1000)],
        [("chr1", 200, 16, 55, [(0, 7), (1, 2), (0, 46)])],
    )
    args = (str(bam), ["chr1"], 1000, [(0, 255, 300)], 0, 0, 10)
    assert _coverage_task(args) == [(0, 0)]
