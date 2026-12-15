import json
import shutil

import pytest

from mobiskua.cli import main
from mobiskua.config import DEFAULTS, new_genome
from mobiskua.genbank import load_genome
from mobiskua.homology import compare, filter_hits
from mobiskua.plot import draw, nice_number


def base_cfg(*paths, **kw):
    cfg = dict(DEFAULTS, genomes=[new_genome(p) for p in paths], compare="none")
    cfg.update(kw)
    return cfg


def test_draw_without_genomes_fails():
    with pytest.raises(ValueError):
        draw(dict(DEFAULTS))


def test_draw_highlights_and_aligns(phage_gbk, second_gbk):
    logs = []
    fig = draw(base_cfg(phage_gbk, second_gbk, highlight="cysH", align="cysH"), logs.append)
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert texts.count("cysH") == 2
    assert not logs                                   # no warning: both rows carry cysH


def test_align_on_missing_gene_warns(phage_gbk):
    logs = []
    draw(base_cfg(phage_gbk, align="nosuchgene"), logs.append)
    assert any("no genome has" in m for m in logs)


def test_cli_saves_figure_and_project(tmp_path, phage_gbk, second_gbk):
    out = tmp_path / "fig.svg"
    main([phage_gbk, second_gbk, "-o", str(out), "--compare", "none", "--species", "1:Poa annua",
          "--group", "1-2:Shared lineage"])
    assert out.exists() and out.stat().st_size > 0
    project = json.load(open(tmp_path / "fig.mobiskua.json"))
    assert project["genomes"][0]["species"] == "Poa annua"
    assert project["genomes"][1]["group"] == "Shared lineage"
    # redraw from the project
    out2 = tmp_path / "again.png"
    main(["--project", str(tmp_path / "fig.mobiskua.json"), "-o", str(out2)])
    assert out2.exists()


def test_filter_hits_drops_weak_and_nested():
    cfg = dict(DEFAULTS)
    lines = [
        # qid sid pid len mm gap qs qe ss se evalue bits
        "a\tb\t80\t300\t0\t0\t1\t900\t1\t900\t1e-50\t500\n",
        "a\tb\t70\t100\t0\t0\t100\t400\t100\t400\t1e-20\t200\n",    # nested in the first
        "a\tb\t20\t300\t0\t0\t1000\t1900\t1000\t1900\t1e-10\t100\n",  # identity below 30
        "a\tb\t90\t200\t0\t0\t2000\t2600\t2600\t2000\t1e-30\t300\n",  # inverted
    ]
    hits = filter_hits(lines, cfg)
    assert len(hits) == 2
    assert [h.identity for h in hits] == [80, 90]
    assert hits[1].inverted and (hits[1].s_start, hits[1].s_end) == (1999, 2600)


def test_nice_number():
    assert nice_number(7) == 1
    assert nice_number(100) == 20


@pytest.mark.skipif(not shutil.which("blastn"), reason="BLAST+ not installed")
def test_blastn_links_identical_genomes(tmp_path, phage_gbk, monkeypatch):
    monkeypatch.setattr("mobiskua.homology.CACHE", str(tmp_path / "cache"))
    row = load_genome(new_genome(phage_gbk))
    hits = compare(row, row, dict(DEFAULTS, compare="blastn"))
    assert any(h.identity == 100 and h.q_end - h.q_start == row["length"] for h in hits)
    assert (tmp_path / "cache").exists()                         # result cached for next time
    draw(base_cfg(phage_gbk, phage_gbk, compare="blastn"), lambda m: None)


def test_draw_records_row_positions(phage_gbk, second_gbk):
    fig = draw(base_cfg(phage_gbk, second_gbk, phage_gbk, group="", title="T"))
    rows = fig.mobiskua_rows
    assert len(rows) == 3
    assert all(bottom < top for bottom, top in rows)
    assert rows[0][0] > rows[1][1] and rows[1][0] > rows[2][1]     # top to bottom, not overlapping
    assert 0 < rows[2][0] and rows[0][1] < fig.get_figheight()


def test_labels_all_names_genes_without_product(tmp_path):
    from conftest import write_gbk
    p = write_gbk(tmp_path / "x.gbk", "x", [(100, 900, 1, dict(gene="tnsA")),
                                           (1000, 1800, 1, dict(product="hypothetical protein"))])
    fig = draw(base_cfg(p, labels="all"))
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert "tnsA" in texts and "hypothetical protein" not in texts
