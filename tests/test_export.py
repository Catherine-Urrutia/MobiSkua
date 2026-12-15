import csv
import shutil

import pytest

from mobiskua.cli import main
from mobiskua.config import DEFAULTS, new_genome
from mobiskua.export import blast_hits, export, genes, to_contig
from mobiskua.homology import Hit


def base_cfg(*genomes, **kw):
    cfg = dict(DEFAULTS, genomes=[g if isinstance(g, dict) else new_genome(g) for g in genomes],
               compare="none")
    cfg.update(kw)
    return cfg


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_genes_carry_element_and_contig_coordinates(phage_gbk):
    g = new_genome(phage_gbk, elements=[dict(start=1, end=2500, kind="provirus", name="phi-1",
                                             source="table"),
                                        dict(start=1150, end=2200, kind="IS", name="IS1", label="IS1A",
                                             source="table")])
    rows = genes(base_cfg(g))
    by = {r["locus_tag"]: r for r in rows}
    assert by["pa_1"]["element"] == "phi-1" and by["pa_1"]["element_kind"] == "provirus"
    assert by["pa_2"]["element"] == "IS1A"            # the innermost element wins
    assert by["pa_4"]["element"] == ""                # host gene
    assert (by["pa_2"]["start"], by["pa_2"]["end"], by["pa_2"]["strand"]) == (1201, 2100, "-")
    assert by["pa_1"]["length_bp"] == 900 and by["pa_1"]["length_aa"] in (299, 300)


def test_scopes(phage_gbk):
    g = new_genome(phage_gbk, elements=[dict(start=1, end=3100, kind="provirus", name="phi-1",
                                             source="table")])
    assert [r["locus_tag"] for r in genes(base_cfg(g), "elements")] == ["pa_1", "pa_2", "pa_3"]
    # cysH carries /amg, the integrase is asked for
    hl = genes(base_cfg(g, highlight="integrase"), "highlighted")
    assert [r["locus_tag"] for r in hl] == ["pa_2", "pa_4"]
    with pytest.raises(ValueError):
        genes(base_cfg(g), "nonsense")


def test_region_limits_the_genes(phage_gbk):
    g = new_genome(phage_gbk, start=1000, end=3100)
    assert [r["locus_tag"] for r in genes(base_cfg(g))] == ["pa_2", "pa_3"]


def test_to_contig_undoes_crop_and_reversal():
    row = dict(crop=(1001, 2000), reversed=False)
    assert to_contig(row, 0, 10) == (1001, 1010)
    row["reversed"] = True                      # row position 0 is contig position 2000
    assert to_contig(row, 0, 10) == (1991, 2000)


def test_export_writes_tables_and_fasta(tmp_path, phage_gbk, second_gbk):
    prefix = str(tmp_path / "out" / "fig")
    paths = export(base_cfg(phage_gbk, second_gbk), prefix, what=("genes", "blast", "faa", "fna"),
                   log=lambda m: None)
    assert [p.rsplit("_", 1)[1] for p in paths] == ["genes.tsv", "cds.faa", "cds.fna"]  # no BLAST
    rows = read_tsv(prefix + "_genes.tsv")
    assert len(rows) == 6 and rows[0]["genome"] == "phage_a" and rows[4]["row"] == "2"
    faa = open(prefix + "_cds.faa").read()
    assert faa.count(">") == 6 and ">pa_2 cysH PAPS reductase [genome=phage_a]" in faa
    assert "[location=phage_a:1201..2100(-)]" in faa


def test_same_genome_twice_gets_unique_fasta_ids(tmp_path, phage_gbk):
    export(base_cfg(phage_gbk, phage_gbk), str(tmp_path / "x"), what=("faa",), log=lambda m: None)
    ids = [l.split()[0] for l in open(tmp_path / "x_cds.faa") if l.startswith(">")]
    assert len(ids) == len(set(ids)) == 8


def test_hit_keeps_old_positional_form():
    assert Hit(0, 10, 0, 10, 90.0, False).length == 0


@pytest.mark.skipif(not shutil.which("blastn"), reason="BLAST+ not installed")
def test_blast_table_in_contig_coordinates(phage_gbk):
    # the same genome twice, the second cropped and reversed: every hit maps back onto itself
    cfg = base_cfg(phage_gbk, new_genome(phage_gbk, start=101, end=4100, reverse=True), compare="blastn")
    hits = blast_hits(cfg, log=lambda m: None)
    best = max(hits, key=lambda h: h["alignment_length"])
    assert best["strand"] == "same" and best["identity"] == 100
    assert (best["query_start"], best["query_end"]) == (best["subject_start"], best["subject_end"])
    assert "pa_2" in best["query_genes"].split(",") and "pa_2" in best["subject_genes"].split(",")


def test_cli_export_next_to_figure(tmp_path, phage_gbk):
    out = tmp_path / "fig.svg"
    main([phage_gbk, "-o", str(out), "--compare", "none", "--export", "--export-scope", "highlighted"])
    assert out.exists()
    assert [r["locus_tag"] for r in read_tsv(tmp_path / "fig_genes.tsv")] == ["pa_2"]


def test_cli_export_only(tmp_path, phage_gbk):
    main([phage_gbk, "-o", str(tmp_path / "fig.svg"), "--compare", "none", "--export-only"])
    assert not (tmp_path / "fig.svg").exists()
    assert (tmp_path / "fig_cds.fna").exists()
