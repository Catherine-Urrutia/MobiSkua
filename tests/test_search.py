import shutil

import pytest

from mobiskua.cli import main
from mobiskua.config import new_genome
from mobiskua.elements import attach, read_table
from mobiskua.records import records
from mobiskua.search import find, references

needs_blastn = pytest.mark.skipif(not shutil.which("blastn"), reason="BLAST+ not installed")


def reference(tmp_path, gbk, start, end, name="Tn7 transposon", file="ref.fa"):
    """A FASTA holding part of a GenBank record's sequence, 1-based inclusive."""
    seq = str(records(gbk)[0].seq)[start - 1:end]
    p = tmp_path / file
    p.write_text(f">{name}\n{seq}\n")
    return str(p)


def test_references_take_the_kind_from_the_description(tmp_path):
    p = tmp_path / "refs.fa"
    p.write_text(">Tn7 transposon\nACGT\n>IS10R insertion sequence\nTTTT\n>unnamed\nGGGG\n")
    refs = references([str(p)])
    assert [(label, kind, length) for label, kind, length, _ in refs.values()] == \
           [("Tn7", "transposon", 4), ("IS10R", "IS", 4), ("unnamed", "element", 4)]
    # one kind for all of them, whatever the descriptions say
    assert {kind for _, kind, _, _ in references([str(p)], "IS").values()} == {"IS"}


@needs_blastn
def test_find_whole_and_partial_copies(tmp_path, phage_gbk):
    ref = reference(tmp_path, phage_gbk, 1001, 2000)                  # 1 kb of phage_a
    found = find([ref], [phage_gbk], min_length=100)
    assert [(e["contig"], e["start"], e["end"], e["kind"], e["label"]) for e in found] == \
           [("phage_a", 1001, 2000, "transposon", "Tn7")]
    assert found[0]["source"] == "blastn" and found[0]["genome"] == "phage_a.gbk"
    # a reference only part of which is in the genome says which part was found
    long_ref = tmp_path / "long.fa"
    long_ref.write_text(f">Tn7 transposon\n{str(records(phage_gbk)[0].seq)[1000:2000]}{'A' * 2000}\n")
    partial = find([str(long_ref)], [phage_gbk], min_length=100)
    assert len(partial) == 1                      # the padding may extend the hit by a few bases
    assert partial[0]["label"].startswith("Tn7 (1-10")


@needs_blastn
def test_find_keeps_the_rows_of_two_assemblies_apart(tmp_path, phage_gbk, second_gbk):
    found = find([reference(tmp_path, phage_gbk, 1001, 2000)], [phage_gbk, second_gbk],
                 min_length=100)
    genomes = [new_genome(phage_gbk), new_genome(second_gbk)]
    assert attach(genomes, found) == []
    assert [len(g["elements"]) for g in genomes] == [1, 0]


@needs_blastn
def test_find_filters_by_identity_and_length(tmp_path, phage_gbk):
    ref = reference(tmp_path, phage_gbk, 1001, 2000)
    assert find([ref], [phage_gbk], min_length=5000) == []
    assert find([ref], [phage_gbk], identity=99.9, min_length=100)


@needs_blastn
def test_cli_find_and_save_table(tmp_path, phage_gbk):
    out = tmp_path / "found.svg"
    table = tmp_path / "elements.tsv"
    main([phage_gbk, "-o", str(out), "--compare", "none", "--find-length", "100",
          "--find", reference(tmp_path, phage_gbk, 1001, 2000), "--find-kind", "IS",
          "--save-table", str(table)])
    assert out.exists()
    assert [(e["contig"], e["start"], e["end"], e["kind"], e["label"]) for e in read_table(str(table))] == \
           [("phage_a", 1001, 2000, "IS", "Tn7")]
