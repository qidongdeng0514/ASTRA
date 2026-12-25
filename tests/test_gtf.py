from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from astra.annotation import load_annotation, resolve_annotation
from astra.genome import contig_key
from astra.reference import convert_gtf_to_refseq
from astra.species import get_species


GTF = """#!genome-build Sscrofa11.1
1\tensembl\ttranscript\t100\t200\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "GENE1";
1\tensembl\texon\t100\t120\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "GENE1";
1\tensembl\texon\t150\t200\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "GENE1";
1\tensembl\ttranscript\t300\t400\t.\t-\t.\tgene_id "G2"; transcript_id "T2"; gene_name "GENE2";
1\tensembl\texon\t300\t320\t.\t-\t.\tgene_id "G2"; transcript_id "T2"; gene_name "GENE2";
1\tensembl\texon\t380\t400\t.\t-\t.\tgene_id "G2"; transcript_id "T2"; gene_name "GENE2";
MT\tensembl\ttranscript\t10\t20\t.\t+\t.\tgene_id "G3"; transcript_id "T3"; gene_name "GENE3";
MT\tensembl\texon\t10\t20\t.\t+\t.\tgene_id "G3"; transcript_id "T3"; gene_name "GENE3";
Un\tensembl\ttranscript\t1\t2\t.\t+\t.\tgene_id "G4"; transcript_id "T4"; gene_name "GENE4";
"""


def test_species_registry_aliases():
    assert get_species("porcine").key == "pig"
    assert get_species("Sus_scrofa").key == "pig"
    assert get_species("bovine").key == "cow"
    assert get_species("Ovis_aries").key == "sheep"
    assert get_species("GRCr8").key == "rat"
    pig = get_species("pig")
    assert pig.annotation_filename == "pig_refseq.ucsc"
    assert "release-116" in pig.gtf_url()
    assert pig.gtf_filename.endswith(".chr.gtf.gz")
    assert len(get_species("cow").chromosomes) == 32
    assert len(get_species("sheep").chromosomes) == 29
    with pytest.raises(KeyError):
        get_species("unknown-species")


def test_convert_gtf_to_refseq_and_load(tmp_path):
    gtf = tmp_path / "test.gtf"
    gtf.write_text(GTF, encoding="utf-8")
    out = tmp_path / "pig_refseq.ucsc"
    stats = convert_gtf_to_refseq(str(gtf), str(out), chromosomes=["1", "MT"])
    assert stats["transcripts"] == 3
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t")[:5] == ["bin", "name", "chrom", "strand", "txStart"]
    assert lines[1].split("\t")[1:6] == ["T1", "1", "+", "99", "200"]
    assert lines[1].split("\t")[8] == "2"
    assert lines[1].split("\t")[9] == "99,149,"
    assert lines[1].split("\t")[10] == "120,200,"
    assert lines[2].split("\t")[1:6] == ["T2", "1", "-", "299", "400"]
    assert lines[3].split("\t")[1:6] == ["T3", "MT", "+", "9", "20"]

    ann = load_annotation(str(out), ["1", "M"])
    assert ann.stats["kept_transcripts"] == 3
    assert ann.gene_tss_all["T1"].pos == 99
    assert ann.gene_tss_all["T2"].pos == 400
    assert ann.gene_tss_all["T3"].pos == 9
    assert ann.transcripts_by_chrom["1"][0].gene == "GENE1"


def test_load_gtf_directly(tmp_path):
    gtf = tmp_path / "test.gtf"
    gtf.write_text(GTF, encoding="utf-8")
    ann = load_annotation(str(gtf), ["1", "M"])
    assert ann.stats["kept_transcripts"] == 3
    assert ann.stats["unique_tss"] == 3
    assert ann.gene_tss_all["T2"].chrom == "1"


def test_genome_alias_finds_species_annotation(tmp_path):
    gtf = tmp_path / "test.gtf"
    gtf.write_text(GTF, encoding="utf-8")
    ann_dir = tmp_path / "annotations"
    ann_dir.mkdir()
    convert_gtf_to_refseq(str(gtf), str(ann_dir / "pig_refseq.ucsc"), chromosomes=["1", "MT"])
    # The canonical annotation name is pig_refseq.ucsc; aliases resolve to it.
    assert resolve_annotation(genome="pig", annotation_dir=str(ann_dir)).name == "pig_refseq.ucsc"
    assert resolve_annotation(genome="Sus_scrofa", annotation_dir=str(ann_dir)).name == "pig_refseq.ucsc"
    assert resolve_annotation(genome="sscrofa11.1", annotation_dir=str(ann_dir)).name == "pig_refseq.ucsc"
    with pytest.raises(Exception):
        resolve_annotation(genome="zzz_unknown_species", annotation_dir=str(ann_dir))


def test_contig_key_mt_consistency():
    assert contig_key("MT") == "M"
    assert contig_key("chrM") == "M"
