import subprocess
import sys
from pathlib import Path

import pytest
from PIL import Image

from gerbil.cli import main

FIXTURE_DIR = Path(__file__).parent / "fixtures"


def test_cli_standard_run(tmp_path):
    output_prefix = tmp_path / "test_output"
    result = subprocess.run(
        [
            sys.executable,
            "-m",
            "gerbil.cli",
            "--index_file",
            str(FIXTURE_DIR / "ilAceEphe1.fai"),
            "--busco_tsv",
            str(FIXTURE_DIR / "ilAceEphe1.tsv"),
            "--haplotype_number",
            "4",
            "--duplication_threshold",
            "0.2",
            "--output_file_prefix",
            str(output_prefix),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    assert "Run was successful!" in result.stdout
    expected_files = [
        tmp_path / "test_output_summary.txt",
        tmp_path / "test_output_busco_sharing.txt",
        tmp_path / "test_output_allsorts.png",
        tmp_path / "test_output_busco_sharing.png",
    ]
    for file in expected_files:
        assert file.exists()
        assert file.stat().st_size > 0

    with Image.open(tmp_path / "test_output_allsorts.png") as img:
        img.verify()

    with Image.open(tmp_path / "test_output_busco_sharing.png") as img:
        img.verify()


def test_cli_hungry_run(tmp_path):
    output_prefix = tmp_path / "hungry_output"

    result = subprocess.run(
        [
            sys.executable,
            "-m",
            "gerbil.cli",
            "--index_file",
            str(FIXTURE_DIR / "ilAceEphe1.fai"),
            "--busco_tsv",
            str(FIXTURE_DIR / "ilAceEphe1.tsv"),
            "--haplotype_number",
            "2",
            "--hungry",
            "--output_file_prefix",
            str(output_prefix),
        ],
        capture_output=True,
        text=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    assert "Run was successful!" in result.stdout

    assert (tmp_path / "hungry_output_summary.txt").exists()
    assert (tmp_path / "hungry_output_hungry.png").exists()

    with Image.open(tmp_path / "hungry_output_hungry.png") as img:
        img.verify()


def test_cli_requires_threshold_or_hungry(monkeypatch):

    monkeypatch.setattr(
        "sys.argv",
        [
            "gerbil",
            "--index_file",
            str(FIXTURE_DIR / "ilAceEphe1.fai"),
            "--busco_tsv",
            str(FIXTURE_DIR / "ilAceEphe1.tsv"),
            "--haplotype_number",
            "4",
        ],
    )

    with pytest.raises(ValueError, match="You must provide"):
        main()
