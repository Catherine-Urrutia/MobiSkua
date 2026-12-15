"""GenBank layouts of different annotators: several contigs per file, gzip, renamed contigs,
RAST ids and merged records, qualifiers that are not PHROG."""
import gzip, random

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from mobiskua.cli import build_parser, config_from_args
from mobiskua.config import new_genome
from mobiskua.elements import attach, element, record_ids, rename_by_sequence, split_rows
from mobiskua.genbank import category_from_product, load_genome
from mobiskua.records import get_record, records


def contig(name, length, seed, cds=(), features=()):
    rng = random.Random(seed)
    rec = SeqRecord(Seq("".join(rng.choice("ACGT") for _ in range(length))), id=name, name=name,
                    description="", annotations={"molecule_type": "DNA"})
    for start, end, quals in cds:
        rec.features.append(SeqFeature(FeatureLocation(start, end, 1), type="CDS",
                                       qualifiers={k: v if isinstance(v, list) else [v]
                                                   for k, v in quals.items()}))
    rec.features += list(features)
    return rec


@pytest.fixture
def assembly(tmp_path):
    """A Bakta-like file: three contigs renamed contig_1..3, and the FASTA the detector saw."""
    recs = [contig(f"contig_{i}", 3000 + 1000 * i, i, [(100, 900, dict(locus_tag=f"X_{i}",
                                                                       product="hypothetical protein"))])
            for i in (1, 2, 3)]
    gbk = tmp_path / "genome.gbff"
    SeqIO.write(recs, str(gbk), "genbank")
    fna = tmp_path / "assembly.fna"
    fna.write_text("".join(f">NODE_{i}_length_{len(r)}\n{r.seq}\n" for i, r in enumerate(recs, 1)))
    return str(gbk), str(fna)


def test_gzipped_file(tmp_path, assembly):
    gbk, _ = assembly
    gz = tmp_path / "genome.gbff.gz"
    with open(gbk, "rb") as a, gzip.open(gz, "wb") as b:
        b.write(a.read())
    assert [r.id for r in records(str(gz))] == ["contig_1", "contig_2", "contig_3"]
    assert load_genome(new_genome(str(gz), record="contig_2"))["length"] == 5000


def test_record_choice_and_name(assembly):
    gbk, _ = assembly
    row = load_genome(new_genome(gbk, record="contig_3"))
    assert (row["name"], row["length"]) == ("contig_3", 6000)
    with pytest.raises(ValueError, match="No record 'contig_9'"):
        get_record(gbk, "contig_9")


def test_split_rows_and_rename_by_sequence(assembly):
    gbk, fna = assembly
    els = [element("NODE_3_length_6000", 1000, 2000, "provirus"),
           element("NODE_1_length_4000", 200, 800, "plasmid")]
    genomes = [new_genome(gbk)]
    assert rename_by_sequence(els, [fna], genomes) == 2
    genomes, multi = split_rows(genomes, els)
    assert [g["record"] for g in genomes] == ["contig_1", "contig_3"] and not multi
    assert attach(genomes, els) == []
    assert [(e["start"], e["kind"]) for e in genomes[1]["elements"]] == [(1000, "provirus")]


def test_cli_splits_whole_assembly(tmp_path, assembly):
    gbk, fna = assembly
    table = tmp_path / "x_provirus.tsv"
    table.write_text("seq_name\tsource_seq\tstart\tend\tlength\tn_genes\tv_vs_c_score\tin_seq_edge\t"
                     "integrases\nNODE_2_length_5000|provirus_1_9\tNODE_2_length_5000\t500\t1500\t"
                     "1001\t1\t1.0\tFalse\tNA\n")
    a = build_parser().parse_args([gbk, "--genomad", str(table), "--assembly", fna, "--compare", "none"])
    cfg = config_from_args(a)
    assert [g["record"] for g in cfg["genomes"]] == ["contig_2"]
    assert cfg["genomes"][0]["elements"][0]["start"] == 500


def test_rast_merged_record_and_ids(tmp_path):
    """RAST genbank_merged: contigs joined into one record, marked by fasta_record features;
    CDS without /locus_tag."""
    rec = contig("6666666.1", 5000, 7, [(2100, 2900, {"product": "Phage integrase",
                                                      "db_xref": ["RAST2:fig|6666666.1.peg.3"]})],
                 [SeqFeature(FeatureLocation(0, 2000), type="fasta_record",
                             qualifiers={"label": ["c1"], "note": ["c1"]}),
                  SeqFeature(FeatureLocation(2000, 5000), type="fasta_record",
                             qualifiers={"label": ["c2"], "note": ["c2"]})])
    path = tmp_path / "rast.gbk"
    SeqIO.write(rec, str(path), "genbank")
    assert record_ids(str(path))["c2"] == 2000
    g = [new_genome(str(path))]
    attach(g, [element("c2", 51, 1000, "provirus")])
    assert (g[0]["elements"][0]["start"], g[0]["elements"][0]["end"]) == (2051, 3000)
    gene = load_genome(g[0])["genes"][0]
    assert gene["locus"] == "fig|6666666.1.peg.3"
    assert gene["product_category"] == "integration and excision"


def test_function_qualifier_only_when_phrog(tmp_path):
    rec = contig("c", 3000, 1, [(0, 300, {"product": "DNA primase", "function": "DNA replication"}),
                                (400, 700, {"product": "tail fibre", "function": "function: tail"})])
    path = tmp_path / "f.gbk"
    SeqIO.write(rec, str(path), "genbank")
    genes = load_genome(new_genome(str(path)))["genes"]
    assert [g["category"] for g in genes] == [None, "tail"]


def test_gene_across_origin(tmp_path):
    f = SeqFeature(CompoundLocation([FeatureLocation(9800, 10000, 1), FeatureLocation(0, 500, 1)]),
                   type="CDS", qualifiers={"product": ["DnaA"]})
    rec = contig("circ", 10000, 2, features=[f])
    path = tmp_path / "circ.gbk"
    SeqIO.write(rec, str(path), "genbank")
    gene = load_genome(new_genome(str(path)))["genes"][0]
    assert (gene["start"], gene["end"]) == (0, 500)


@pytest.mark.parametrize("product, category", [
    ("Mobile element protein", "integration and excision"),                 # RAST
    ("IS3 family transposase ISCgl1", "integration and excision"),          # Prokka/Bakta
    ("Phage terminase, large subunit", "head and packaging"),               # RAST
    ("Phage head-tail joining protein", "connector"),
    ("Phage protein", "unknown function"),
    ("putative phage protein", "unknown function"),
    ("Conjugal transfer protein TraG", "conjugation and mobilization"),
    ("MobA/MobL family relaxase", "conjugation and mobilization"),
    ("Type IV secretion system protein VirB4", "conjugation and mobilization"),
    ("Replication initiation protein RepA", "plasmid replication and maintenance"),
    ("Chromosomal replication initiator protein DnaA", "DNA, RNA and nucleotide metabolism"),
    ("replication initiation O-like", "DNA, RNA and nucleotide metabolism"),       # phage lambda
    ("Plasmid stabilization protein", "plasmid replication and maintenance"),
    ("ParA family protein", "plasmid replication and maintenance"),
    ("Type II toxin-antitoxin system RelE/ParE family toxin", "moron, auxiliary metabolic gene and host takeover"),
    ("DUF1919 domain-containing protein", "unknown function"),
])
def test_product_vocabularies(product, category):
    assert category_from_product(product) == category


@pytest.mark.filterwarnings("ignore:Increasing length of locus line")
def test_prokka_glued_locus_line(tmp_path):
    """Prokka 1.14-1.15 with long contig names: name glued to the length, date on the next line."""
    rec = contig("NODE_3_length_3000_cov_23.418", 3000, 4, [(10, 400, dict(locus_tag="P_00001",
                                                                           product="Phage integrase"))])
    good = tmp_path / "ok.gbk"
    SeqIO.write(rec, str(good), "genbank")
    text = good.read_text().splitlines(keepends=True)
    text[0] = "LOCUS       NODE_3_length_3000_cov_23.4183000 bp   DNA linear\n26-OCT-2026\n"
    bad = tmp_path / "prokka.gbk"
    bad.write_text("".join(text))
    rec = get_record(str(bad))
    assert (rec.id, len(rec), rec.annotations["date"]) == ("NODE_3_length_3000_cov_23.418", 3000,
                                                           "26-OCT-2026")
    assert load_genome(new_genome(str(bad)))["genes"][0]["locus"] == "P_00001"


def test_snapgene_labels_give_names_and_categories():
    from mobiskua.genbank import category_from_product, names
    assert names({"label": ["tnp CDS"]}) == ("tnp", "")
    assert names({"label": ["aph(3'')-Ib CDS"]}) == ("aph(3'')-Ib", "")
    assert names({"label": ["CDS"]}) == ("", "")
    assert names({"label": ["Frameshift due to insertion around 105337. (3' truncated)"]})[1].startswith("Frameshift")
    assert names({"gene": ["cysH"], "label": ["other CDS"]}) == ("cysH", "")
    for gene, cat in [("tnsA", "integration and excision"), ("intI2", "integration and excision"),
                      ("traI", "conjugation and mobilization"), ("pilS", "conjugation and mobilization"),
                      ("repA", "plasmid replication and maintenance"), ("blaTEM-1", "antimicrobial resistance"),
                      ("aadA1", "antimicrobial resistance"), ("sul2", "antimicrobial resistance"),
                      ("dfrA1", "antimicrobial resistance"), ("yubM", "unknown function")]:
        assert category_from_product("", gene) == cat, gene
    assert category_from_product("class A beta-lactamase TEM-1") == "antimicrobial resistance"
