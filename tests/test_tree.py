import json
import shutil

import pytest

from mobiskua import families as fam
from mobiskua.cli import main
from mobiskua.config import DEFAULTS, load_project, new_genome, to_command
from mobiskua.plot import draw
from mobiskua.tree import layout, norm


def cfg_with(genomes, **kw):
    cfg = dict(DEFAULTS, genomes=genomes, compare="none")
    cfg.update(kw)
    return cfg


def newick(tmp_path, text):
    p = tmp_path / "t.nwk"
    p.write_text(text)
    return str(p)


def test_norm():
    assert norm("'Phage lambda'") == norm("phage_lambda") == "phage_lambda"


def test_rows_follow_leaves_extra_leaves_pruned(tmp_path, phage_gbk, second_gbk):
    t = newick(tmp_path, "((phage_b:0.1,other:0.5)90:0.2,Phage_A:0.3);")
    logs = []
    order, info = layout(cfg_with([new_genome(phage_gbk), new_genome(second_gbk)], tree=t), logs.append)
    assert order == [1, 0] and info["lengths"]
    assert [l.name for l in info["tree"].get_terminals()] == ["phage_b", "Phage_A"]
    assert any("other" in m for m in logs)


def test_match_by_given_name_first(tmp_path, phage_gbk):
    # the same file twice, told apart by the names given to the rows
    t = newick(tmp_path, "(second,first);")
    genomes = [new_genome(phage_gbk, name="first"), new_genome(phage_gbk, name="second")]
    assert layout(cfg_with(genomes, tree=t), lambda m: None)[0] == [1, 0]


def test_rows_without_leaf_go_below(tmp_path, phage_gbk, second_gbk):
    t = newick(tmp_path, "(phage_b,x,phage_a);")
    genomes = [new_genome(second_gbk, name="extra"), new_genome(phage_gbk), new_genome(second_gbk)]
    logs = []
    order, info = layout(cfg_with(genomes, tree=t), logs.append)
    assert order == [2, 1, 0] and not info["lengths"]          # no branch lengths: cladogram
    assert any("not in the tree" in m for m in logs)


def test_tree_matching_one_row_is_not_drawn(tmp_path, phage_gbk, second_gbk):
    t = newick(tmp_path, "(phage_a,x,y);")
    logs = []
    order, info = layout(cfg_with([new_genome(phage_gbk), new_genome(second_gbk)], tree=t), logs.append)
    assert info is None and order == [0, 1] and any("matches 1 row" in m for m in logs)


def test_gene_content_tree(phage_gbk, second_gbk, monkeypatch):
    # rows 1 and 3 share every family, row 2 shares none
    genomes = [new_genome(phage_gbk), new_genome(second_gbk), new_genome(phage_gbk, name="copy")]

    def pairs(proteins, evalue=1e-5):
        return [(i, i + 6, 100.0, len(proteins[i])) for i in range(4)]
    monkeypatch.setattr(fam, "blastp_pairs", pairs)
    order, info = layout(cfg_with(genomes, tree="genes"), lambda m: None)
    assert info["gene_content"] and info["lengths"]
    assert abs(order.index(0) - order.index(2)) == 1           # the two copies are neighbours


def test_draw_with_tree_and_groups(tmp_path, phage_gbk, second_gbk):
    t = newick(tmp_path, "((phage_b:0.1,phage_a:0.1)95:0.1,copy:0.3);")
    genomes = [new_genome(phage_gbk, group="G1"), new_genome(second_gbk, group="G1"),
               new_genome(phage_gbk, name="copy", group="G2")]
    fig = draw(cfg_with(genomes, tree=t, ladderize=True))
    assert len(fig.axes) == 3                                   # rows, legend, tree
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert "A" in texts and "B" in texts and "95" in texts
    assert len(fig.mobiskua_order) == 3 and sorted(fig.mobiskua_order) == [0, 1, 2]


def test_project_keeps_tree_relative(tmp_path, phage_gbk, second_gbk):
    t = newick(tmp_path, "(phage_b,phage_a);")
    out = tmp_path / "fig.svg"
    main([phage_gbk, second_gbk, "-o", str(out), "--compare", "none", "--tree", t, "--ladderize"])
    saved = json.load(open(tmp_path / "fig.mobiskua.json"))
    assert saved["tree"] == "t.nwk" and saved["ladderize"]
    cfg = load_project(tmp_path / "fig.mobiskua.json")
    assert cfg["tree"] == t
    assert "--tree" in to_command(cfg) and "--ladderize" in to_command(cfg)


@pytest.mark.skipif(not shutil.which("blastp"), reason="BLAST+ not installed")
def test_cli_gene_content_tree(tmp_path, phage_gbk, second_gbk):
    out = tmp_path / "fig.png"
    main([phage_gbk, second_gbk, "-o", str(out), "--compare", "none", "--tree", "genes"])
    assert out.exists() and json.load(open(tmp_path / "fig.mobiskua.json"))["tree"] == "genes"


@pytest.mark.skipif(not shutil.which("blastn"), reason="BLAST+ not installed")
def test_exported_blast_pairs_follow_the_tree(tmp_path, phage_gbk, second_gbk):
    from mobiskua.export import blast_hits
    t = newick(tmp_path, "(phage_b,(phage_a,copy));")
    genomes = [new_genome(phage_gbk), new_genome(second_gbk), new_genome(phage_gbk, name="copy")]
    hits = blast_hits(cfg_with(genomes, tree=t, compare="blastn"), lambda m: None)
    # drawn order: phage_b, phage_a, copy; the identical copies are neighbours (rows 1 and 3)
    assert {(h["query_row"], h["subject_row"]) for h in hits if h["identity"] == 100} == {(1, 3)}
