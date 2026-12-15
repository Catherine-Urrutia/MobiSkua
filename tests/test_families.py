import csv
import random
import shutil

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from mobiskua import families as fam
from mobiskua.config import DEFAULTS, new_genome
from mobiskua.export import export


def gene(locus, aa, row=1, genome="g", name="", product="hypothetical protein"):
    return dict(row=row, genome=genome, locus_tag=locus, gene=name, product=product, aa=aa,
                phrog_category="", category_from_product="unknown function", element_kind="")


def test_linkage_needs_identity_and_coverage_of_both(monkeypatch):
    genes = [gene("a1", "M" * 100), gene("b1", "M" * 100, 2, "h"), gene("c1", "M" * 400, 2, "h"),
             gene("d1", "M" * 100, 3, "k")]
    pairs = [(0, 1, 90.0, 95),      # linked
             (0, 2, 90.0, 95),      # covers only a quarter of c1
             (1, 3, 25.0, 100)]     # identity too low
    monkeypatch.setattr(fam, "blastp_pairs", lambda proteins, evalue=1e-5: pairs)
    fams = fam.families(genes, log=lambda m: None)
    assert [g["family"] for g in genes] == ["F001", "F001", "F002", "F003"]
    assert len(fams) == 3
    # a lower identity threshold joins d1 too (through b1)
    fam.families(genes, identity=20, log=lambda m: None)
    assert genes[3]["family"] == "F001"


def test_tables(monkeypatch):
    genes = [gene("a1", "M", 1, "phA", "cysH"), gene("a2", "M", 1, "phA"),
             gene("b1", "M", 2, "phB", product="PAPS reductase"), gene("c1", "M", 3, "phA")]
    monkeypatch.setattr(fam, "blastp_pairs", lambda proteins, evalue=1e-5: [(0, 2, 80.0, 1), (0, 3, 80.0, 1)])
    fams = fam.families(genes, log=lambda m: None)
    rows, cols = fam.presence_table(fams, genes)
    assert cols[-3:] == ["phA (row 1)", "phB", "phA (row 3)"]      # duplicated names get the row
    first = rows[0]
    assert (first["name"], first["genomes"], first["core"]) == ("cysH", 3, "yes")
    assert first["phA (row 1)"] == "a1" and first["phB"] == "b1"
    assert rows[1]["phB"] == "" and rows[1]["core"] == ""
    matrix, mcols = fam.shared_matrix(fams, genes)
    assert matrix[0]["genome"] == "phA (row 1)" and matrix[0]["phA (row 1)"] == 2
    assert matrix[0]["phB"] == 1 and matrix[1]["phA (row 1)"] == 1


def write_orfs(path, name, orfs, seed):
    """A genome made of the given ORFs (nucleotide strings) separated by random spacers."""
    rng = random.Random(seed)
    seq, feats = "", []
    for locus, nt in orfs:
        seq += "".join(rng.choice("ACGT") for _ in range(100))
        feats.append(SeqFeature(FeatureLocation(len(seq), len(seq) + len(nt), strand=1), type="CDS",
                                qualifiers={"locus_tag": [locus], "product": ["hypothetical protein"]}))
        seq += nt
    seq += "A" * 100
    rec = SeqRecord(Seq(seq), id=name, name=name, annotations={"molecule_type": "DNA"}, features=feats)
    SeqIO.write(rec, str(path), "genbank")
    return str(path)


def orf(rng, codons=150):
    sense = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    return "ATG" + "".join(rng.choice(sense) for _ in range(codons)) + "TAA"


@pytest.mark.skipif(not shutil.which("blastp"), reason="BLAST+ not installed")
def test_export_families_with_blastp(tmp_path):
    rng = random.Random(7)
    shared, own_a, own_b = orf(rng), orf(rng), orf(rng)
    a = write_orfs(tmp_path / "a.gbk", "a", [("a1", shared), ("a2", own_a)], 1)
    b = write_orfs(tmp_path / "b.gbk", "b", [("b1", own_b), ("b2", shared)], 2)
    cfg = dict(DEFAULTS, genomes=[new_genome(a), new_genome(b)], compare="none")
    prefix = str(tmp_path / "x")
    export(cfg, prefix, what=("genes", "families"), log=lambda m: None)
    with open(prefix + "_families.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert [(r["a"], r["b"], r["core"]) for r in rows] == [("a1", "b2", "yes"), ("a2", "", ""), ("", "b1", "")]
    with open(prefix + "_genes.tsv") as fh:
        assert [r["family"] for r in csv.DictReader(fh, delimiter="\t")] == ["F001", "F002", "F003", "F001"]
    with open(prefix + "_shared.tsv") as fh:
        assert list(csv.reader(fh, delimiter="\t"))[1] == ["a", "2", "1"]


def test_without_blastp_the_rest_is_still_exported(tmp_path, phage_gbk, monkeypatch):
    monkeypatch.setattr(fam, "blast_exe", lambda name: None)
    logs = []
    paths = export(dict(DEFAULTS, genomes=[new_genome(phage_gbk)], compare="none"), str(tmp_path / "x"),
                   what=("genes", "families"), log=logs.append)
    assert [p.rsplit("_", 1)[1] for p in paths] == ["genes.tsv"]
    assert any("blastp" in m for m in logs)
