"""Things that differ on Windows: drives, Excel files, where BLAST+ lives."""
import os
import shutil

import pytest

from mobiskua import config, homology
from mobiskua.elements import read_table


def test_relative_path_on_another_drive_stays_absolute(monkeypatch, tmp_path):
    def other_drive(path, start):
        raise ValueError("path is on mount 'D:', start on mount 'C:'")
    monkeypatch.setattr(config.os.path, "relpath", other_drive)
    assert config.relative(str(tmp_path / "a.gbk"), str(tmp_path)) == str(tmp_path / "a.gbk")


def test_table_saved_by_excel_with_bom_and_crlf(tmp_path):
    p = tmp_path / "mine.tsv"
    p.write_bytes("﻿contig\tstart\tend\tkind\r\nNODE_1\t10\t500\tIS\r\n".encode("utf-8"))
    (el,) = read_table(str(p))
    assert (el["contig"], el["start"], el["end"], el["kind"]) == ("NODE_1", 10, 500, "IS")


def test_species_with_accents_survive_the_project(tmp_path, phage_gbk):
    cfg = dict(config.DEFAULTS, genomes=[config.new_genome(phage_gbk, species="Pseudomonas sp. Ñandú")])
    path = config.save_project(cfg, str(tmp_path / "fig.svg"))
    assert config.load_project(path)["genomes"][0]["species"] == "Pseudomonas sp. Ñandú"


def test_blast_folder_from_environment(monkeypatch, tmp_path):
    exe = tmp_path / ("blastn.exe" if os.name == "nt" else "blastn")
    exe.write_text("#!/bin/sh\n")
    exe.chmod(0o755)
    monkeypatch.setenv("MOBISKUA_BLAST", str(tmp_path))
    found = homology.blast_exe("blastn")
    assert os.path.normcase(os.path.splitext(found)[0]) == os.path.normcase(str(tmp_path / "blastn"))


def test_missing_blast_is_explained(monkeypatch, tmp_path):
    monkeypatch.setattr(homology, "blast_exe", lambda name: None)
    with pytest.raises(RuntimeError, match="Install BLAST"):
        homology.run_blast(["blastn", "-version"], str(tmp_path))


@pytest.mark.skipif(not shutil.which("blastn"), reason="BLAST+ not installed")
def test_blast_runs_in_a_folder_with_spaces(monkeypatch, tmp_path, phage_gbk):
    from mobiskua.genbank import load_genome
    monkeypatch.setattr(homology, "CACHE", str(tmp_path / "cache with spaces"))
    row = load_genome(config.new_genome(phage_gbk))
    hits = homology.compare(row, row, dict(config.DEFAULTS, compare="blastn"))
    assert hits and max(h.identity for h in hits) == 100


def test_project_saved_on_windows_opens_anywhere(tmp_path, phage_gbk):
    out = tmp_path / "out"
    out.mkdir()
    cfg = dict(config.DEFAULTS, genomes=[config.new_genome(phage_gbk)])
    path = config.save_project(cfg, str(out / "fig.svg"))
    text = open(path, encoding="utf-8").read().replace('"../', '"..\\\\')
    open(path, "w", encoding="utf-8").write(text)
    assert config.load_project(path)["genomes"][0]["file"] == phage_gbk
