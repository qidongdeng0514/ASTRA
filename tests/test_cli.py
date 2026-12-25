from __future__ import annotations

import json
from pathlib import Path

from astra.cli import main

from .helpers import write_annotation, write_bam


def _setup(tmp_path):
    treat = tmp_path / "treatment.bam"
    control = tmp_path / "control.bam"
    write_bam(
        treat,
        [("chr1", 1000)],
        [
            ("chr1", 100, 0, 50, None),
            ("chr1", 120, 0, 50, None),
            ("chr1", 140, 0, 50, None),
            ("chr1", 160, 0, 50, None),
            ("chr1", 180, 0, 50, None),
            ("chr1", 600, 0, 50, None),
            ("chr1", 620, 0, 50, None),
            ("chr1", 900, 0, 50, None),
            ("chr1", 920, 0, 50, None),
        ],
    )
    # Different chromosome naming style on purpose.
    write_bam(control, [("1", 1000)], [("1", 600, 0, 50, None)])
    ann = tmp_path / "test_refseq.ucsc"
    write_annotation(
        ann,
        [
            ("NM_1", "chr1", "+", 100, 300, "GENE1"),
            ("NM_2", "chr1", "-", 500, 600, "GENE2"),
            ("NM_3", "chr1", "+", 900, 1000, "GENE3"),
        ],
    )
    bed = tmp_path / "peaks.bed"
    bed.write_text(
        "1\t100\t200\tp1\n"
        "1\t250\t350\tp2\n"
        "1\t600\t700\tp3\n"
        "1\t900\t950\tp4\n",
        encoding="utf-8",
    )
    return treat, control, ann, bed


def test_check_handles_chr_name_mismatch(tmp_path):
    treat, control, ann, bed = _setup(tmp_path)
    rc = main(
        [
            "check",
            "--annotation",
            str(ann),
            "-i",
            str(bed),
            "-r",
            str(treat),
            "-c",
            str(control),
        ]
    )
    assert rc == 0


def test_end_to_end(tmp_path):
    treat, control, ann, bed = _setup(tmp_path)
    out = tmp_path / "result"
    rc = main(
        [
            "run",
            "--annotation",
            str(ann),
            "-i",
            str(bed),
            "-r",
            str(treat),
            "-c",
            str(control),
            "-o",
            str(out),
            "--stitch",
            "100",
            "--gene-id",
            "symbol",
            "--no-rpm",
            "--threads",
            "1",
        ]
    )
    assert rc == 0

    table = out / "peaks_AllStitched.table.txt"
    assert table.is_file()
    data = []
    for line in table.read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            continue
        data.append(line.split("\t"))
    assert data[0][-2:] == ["stitchedPeakRank", "isSuper"]
    assert len(data) == 4  # header + 3 stitched regions
    assert {row[1] for row in data[1:]} == {"chr1"}
    assert {row[4] for row in data[1:]} == {"2", "1"}  # p1+p2 merged

    # Output naming/chromosome harmonisation and all expected files.
    assert (out / "gff" / "peaks.gff").is_file()
    assert (out / "gff" / "peaks_0.1KB_STITCHED.gff").is_file()
    assert (out / "peaks_Stitched_withSuper.bed").is_file()
    assert (out / "peaks_SuperStitched.bed").is_file()
    assert (out / "peaks_Plot_points.png").is_file()
    assert (out / "peaks_AllStitched_REGION_TO_GENE.txt").is_file()
    assert (out / "peaks_AllStitched_GENE_TO_REGION.txt").is_file()
    assert (out / "peaks_SuperStitched_REGION_TO_GENE.txt").is_file()
    assert (out / "peaks_SuperStitched_GENE_TO_REGION.txt").is_file()

    manifest = json.loads((out / "peaks.astra.json").read_text(encoding="utf-8"))
    assert manifest["tool"] == "ASTRA"
    assert manifest["region_stats"]["regions"] == 3
    assert manifest["bams"][1]["name"] == "control.bam"
    assert manifest["parameters"]["gene_id"] == "symbol"
    assert manifest["parameters"]["mode"] == "rose"
    assert manifest["calibration"] is None


def _calibration_setup(tmp_path, n_peaks=10):
    treat_reads = []
    control_reads = []
    starts = [100 + 200 * i for i in range(n_peaks)]
    for i, p in enumerate(starts):
        n_reads = 20 if i < 3 else 2
        for _ in range(n_reads):
            treat_reads.append(("chr1", p, 0, 50, None))
        control_reads.append(("chr1", p, 0, 50, None))
    treat = tmp_path / "treatment.bam"
    control = tmp_path / "control.bam"
    write_bam(treat, [("chr1", 5000)], treat_reads)
    write_bam(control, [("chr1", 5000)], control_reads)
    ann = tmp_path / "test_refseq.ucsc"
    write_annotation(ann, [("NM_1", "chr1", "+", 4000, 4500, "GENE1")])
    bed = tmp_path / "peaks.bed"
    bed.write_text(
        "".join(f"1\t{p}\t{p + 50}\tp{i}\n" for i, p in enumerate(starts)),
        encoding="utf-8",
    )
    return treat, control, ann, bed


def test_calibrated_silencer_interface(tmp_path):
    treat, control, ann, bed = _calibration_setup(tmp_path)
    out = tmp_path / "calibrated"
    rc = main(
        [
            "run",
            "--annotation",
            str(ann),
            "-i",
            str(bed),
            "-r",
            str(treat),
            "-c",
            str(control),
            "--mode",
            "calibrated",
            "--fdr-threshold",
            "0.1",
            "--element-type",
            "silencer",
            "--mark",
            "H3K27me3",
            "--stitch",
            "0",
            "--no-rpm",
            "--threads",
            "1",
            "-o",
            str(out),
        ]
    )
    assert rc == 0
    calibrated = out / "peaks_Calibrated.table.txt"
    assert calibrated.is_file()
    manifest = json.loads((out / "peaks.astra.json").read_text(encoding="utf-8"))
    assert manifest["parameters"]["mode"] == "calibrated"
    assert manifest["parameters"]["element_type"] == "silencer"
    assert manifest["parameters"]["mark"] == "H3K27me3"
    assert manifest["calibration"]["method"] == "bayesian_two_segment_rank_change_point"
    assert manifest["calibration"]["n_calibrated"] >= 1
    assert calibrated.name in manifest["outputs"]


def test_calibrated_mode_requires_control(tmp_path):
    treat, _control, ann, bed = _calibration_setup(tmp_path)
    rc = main(
        [
            "run",
            "--annotation",
            str(ann),
            "-i",
            str(bed),
            "-r",
            str(treat),
            "--mode",
            "calibrated",
            "--stitch",
            "0",
            "--no-rpm",
            "--threads",
            "1",
            "-o",
            str(tmp_path / "no_control"),
        ]
    )
    assert rc == 1


def test_exclude_chroms(tmp_path):
    treat = tmp_path / "treat.bam"
    write_bam(
        treat,
        [("chr1", 1000), ("MT", 300)],
        [
            ("chr1", 100, 0, 50, None),
            ("chr1", 300, 0, 50, None),
            ("MT", 20, 0, 50, None),
        ],
    )
    ann = tmp_path / "refseq.ucsc"
    write_annotation(
        ann,
        [("NM_1", "chr1", "+", 50, 500, "GENE1")],
    )
    bed = tmp_path / "peaks.bed"
    bed.write_text(
        "chr1\t100\t200\tp1\n"
        "chr1\t300\t400\tp2\n"
        "MT\t10\t100\tmtp\n",
        encoding="utf-8",
    )
    out = tmp_path / "no_mt"
    rc = main(
        [
            "run", "--annotation", str(ann), "-i", str(bed), "-r", str(treat),
            "-o", str(out), "--stitch", "50", "--no-rpm",
            "--exclude-chroms", "MT", "--threads", "1",
        ]
    )
    assert rc == 0
    table = out / "peaks_AllStitched.table.txt"
    data = []
    for line in table.read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            continue
        data.append(line.split("\t"))
    assert len(data) == 3  # header + two chr1 regions
    assert {row[1] for row in data[1:]} == {"chr1"}
    manifest = json.loads((out / "peaks.astra.json").read_text(encoding="utf-8"))
    assert manifest["region_stats"]["excluded_chrom_peaks"] == 1
