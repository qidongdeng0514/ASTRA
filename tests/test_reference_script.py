from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

from .test_gtf import GTF


def test_prepare_reference_script_annotation_only(tmp_path):
    gtf = tmp_path / "pig.gtf"
    gtf.write_text(GTF, encoding="utf-8")
    out = tmp_path / "ref"
    script = Path(__file__).resolve().parents[1] / "scripts" / "prepare_reference.py"
    subprocess.run(
        [
            sys.executable, str(script),
            "--species", "pig",
            "--gtf", str(gtf),
            "--chromosomes", "1,MT",
            "--out-dir", str(out),
            "--no-symlinks",
        ],
        check=True,
    )
    assert (out / "pig_refseq.ucsc").is_file()
    manifest = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["species"]["key"] == "pig"
    assert manifest["parameters"]["chromosomes"] == ["1", "MT"]
    assert manifest["annotation"]["transcripts"] == 3
    assert manifest["files"]["annotation"] == str((out / "pig_refseq.ucsc").resolve())
