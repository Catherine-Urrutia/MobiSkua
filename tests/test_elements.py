import json

import pytest

from mobiskua.cli import main
from mobiskua.config import DEFAULTS, new_genome
from mobiskua.elements import (attach, kind_in, parse_element, read_checkv, read_genomad,
                               read_integronfinder, read_table, to_row, write_table)
from mobiskua.genbank import load_genome
from mobiskua.plot import draw, in_element

# headers copied from real geNomad 1.x and CheckV 1.x outputs
PROVIRUS = ("seq_name\tsource_seq\tstart\tend\tlength\tn_genes\tv_vs_c_score\tin_seq_edge\tintegrases\n"
            "phage_a|provirus_1101_4200\tphage_a\t1101\t4200\t3100\t3\t40.1\tFalse\tphage_a_4\n"
            "other|provirus_1_9000\tother\t1\t9000\t9000\t9\t30.0\tTrue\tNA\n")
VIRUS_SUMMARY = ("seq_name\tlength\ttopology\tcoordinates\tn_genes\tgenetic_code\tvirus_score\tfdr\t"
                 "n_hallmarks\tmarker_enrichment\ttaxonomy\n"
                 "phage_a|provirus_1101_4200\t3100\tProvirus\t1101-4200\t3\t11\t0.97\tNA\t2\t30.1\tViruses;\n"
                 "free_1\t25000\tNo terminal repeats\tNA\t30\t11\t0.95\tNA\t5\t40.2\tViruses;\n")
PLASMID_SUMMARY = ("seq_name\tlength\ttopology\tn_genes\tgenetic_code\tplasmid_score\tfdr\tn_hallmarks\t"
                   "marker_enrichment\tconjugation_genes\tamr_genes\n"
                   "plas_1\t7053\tNo terminal repeats\t6\t11\t0.98\tNA\t0\t1.7\tNA\tNA\n")
CHECKV = ("contig_id\tcontig_length\ttotal_genes\tviral_genes\thost_genes\tprovirus\tproviral_length\t"
          "host_length\tregion_types\tregion_lengths\tregion_coords_bp\tregion_coords_genes\t"
          "region_viral_genes\tregion_host_genes\n"
          "phage_a\t6000\t4\t3\t1\tYes\t3000\t3000\thost,viral\t1000,5000\t1-1000,1001-6000\t1-1,2-4\t0,3\t1,0\n"
          "free_1\t19147\t34\t9\t1\tNo\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n")


# rows copied from real IntegronFinder 2.0 output, with the coordinates moved onto phage_a
INTEGRONS = (
    "# cmd: integron_finder --local-max --gbk assembly.fna\n"
    "ID_integron\tID_replicon\telement\tpos_beg\tpos_end\tstrand\tevalue\ttype_elt\tannotation\tmodel\t"
    "type\tdefault\tdistance_2attC\tconsidered_topology\n"
    "integron_01\tphage_a\tPc_int1\t1101\t1127\t-1\tNA\tPromoter\tPc_1\tNA\tcomplete\tYes\tNA\tcirc\n"
    "integron_01\tphage_a\tphage_a_1\t1131\t2090\t1\t1.9e-25\tprotein\tintI\tintersection_tyr_intI\t"
    "complete\tYes\tNA\tcirc\n"
    "integron_01\tphage_a\tattc_001\t2300\t2359\t-1\t1e-09\tattC\tattC\tattc_4\tcomplete\tYes\tNA\tcirc\n"
    "integron_01\tphage_a\tphage_a_3\t2400\t3200\t-1\tNA\tprotein\tprotein\tNA\tcomplete\tYes\tNA\tcirc\n"
    "integron_01\tother\tother_7\t500\t900\t1\tNA\tprotein\tprotein\tNA\tCALIN\tYes\tNA\tlin\n"
    "integron_01\tother\tattc_001\t920\t980\t-1\t0.0019\tattC\tattC\tattc_4\tCALIN\tYes\tNA\tlin\n")
# the merged table IntegronFinder writes for several replicons has its columns in alphabetical order
INTEGRONS_MERGED = (
    "ID_integron\tID_replicon\tannotation\tconsidered_topology\tdefault\tdistance_2attC\telement\t"
    "evalue\tmodel\tpos_beg\tpos_end\tstrand\ttype\ttype_elt\n"
    "integron_01\tphage_a\tintI\tlin\tNo\tNA\tphage_a_1\t1.9e-25\tintersection_tyr_intI\t1131\t2090\t1\t"
    "In0\tprotein\n")


def write(tmp_path, name, text):
    p = tmp_path / name
    p.write_text(text)
    return str(p)


def test_read_genomad_provirus_table(tmp_path):
    els = read_genomad(write(tmp_path, "x_provirus.tsv", PROVIRUS))
    assert [(e["contig"], e["start"], e["end"], e["kind"]) for e in els] == \
           [("phage_a", 1101, 4200, "provirus"), ("other", 1, 9000, "provirus")]


def test_read_genomad_virus_and_plasmid_summaries(tmp_path):
    v = read_genomad(write(tmp_path, "x_virus_summary.tsv", VIRUS_SUMMARY))
    assert (v[0]["contig"], v[0]["kind"], v[0]["start"], v[0]["end"]) == ("phage_a", "provirus", 1101, 4200)
    assert (v[1]["contig"], v[1]["kind"], v[1]["start"], v[1]["end"]) == ("free_1", "virus", 1, 25000)
    p = read_table(write(tmp_path, "x_plasmid_summary.tsv", PLASMID_SUMMARY))
    assert (p[0]["contig"], p[0]["kind"], p[0]["end"]) == ("plas_1", "plasmid", 7053)


def test_read_checkv_viral_regions(tmp_path):
    path = write(tmp_path, "contamination.tsv", CHECKV)
    els = read_table(path)
    assert els == read_checkv(path)
    assert [(e["contig"], e["start"], e["end"], e["source"]) for e in els] == [("phage_a", 1001, 6000, "CheckV")]


def test_read_integronfinder_groups_the_rows_of_each_integron(tmp_path):
    path = write(tmp_path, "assembly.integrons", INTEGRONS)
    els = read_table(path)
    assert els == read_integronfinder(path)
    # one element per integron, from its first base (the promoter) to its last, by replicon
    assert [(e["contig"], e["start"], e["end"], e["kind"], e["label"]) for e in els] == \
           [("phage_a", 1101, 3200, "integron", "complete"), ("other", 500, 980, "integron", "CALIN")]
    assert els[0]["source"] == "IntegronFinder" and els[0]["name"] == "phage_a|integron_01"


def test_read_integronfinder_merged_columns_and_In0(tmp_path):
    els = read_table(write(tmp_path, "merged.integrons", INTEGRONS_MERGED))
    assert [(e["start"], e["end"], e["label"]) for e in els] == [(1131, 2090, "In0")]


def test_cli_with_integronfinder_table(tmp_path, phage_gbk):
    out = tmp_path / "integron.svg"
    main([phage_gbk, "-o", str(out), "--compare", "none",
          "--integronfinder", write(tmp_path, "assembly.integrons", INTEGRONS),
          "--save-table", str(tmp_path / "elements.tsv")])
    assert out.exists()
    # the saved table is read back as the same element
    els = read_table(str(tmp_path / "elements.tsv"))
    assert [(e["contig"], e["start"], e["end"], e["kind"], e["label"]) for e in els] == \
           [("phage_a", 1101, 3200, "integron", "complete")]


def test_write_table_keeps_the_genome_of_each_row(tmp_path, phage_gbk, second_gbk):
    genomes = [new_genome(phage_gbk, elements=[dict(start=10, end=99, kind="IS", label="IS10R")]),
               new_genome(second_gbk, elements=[dict(start=1, end=50, kind="transposon")])]
    path = str(tmp_path / "elements.tsv")
    assert write_table(path, genomes) == 2
    assert open(path).read().splitlines()[1:] == ["phage_a\tphage_a\t10\t99\tIS\tIS10R",
                                                  "phage_b\tphage_b\t1\t50\ttransposon\t"]
    # read back, each element returns to its own row and not to the other's
    again = [new_genome(phage_gbk), new_genome(second_gbk)]
    attach(again, read_table(path))
    assert [[(e["start"], e["kind"]) for e in g["elements"]] for g in again] == \
           [[(10, "IS")], [(1, "transposon")]]


def test_kind_in_a_fasta_description():
    assert kind_in(" transposon of Tn7") == "transposon"
    assert kind_in("insertion sequence") == "IS"
    assert kind_in("a 14 kb reference") == "element"
    assert kind_in("a 14 kb reference", "transposon") == "transposon"


def test_unknown_table_is_rejected(tmp_path):
    with pytest.raises(ValueError):
        read_genomad(write(tmp_path, "x.tsv", "a\tb\n1\t2\n"))


def test_parse_element():
    el = parse_element("7,358-29,312:provirus")
    assert (el["start"], el["end"], el["kind"]) == (7358, 29312, "provirus")
    assert parse_element("500-100")["start"] == 100
    with pytest.raises(ValueError):
        parse_element("1-10:transposon-ish")


def test_to_row_crop_reverse_and_open_ends():
    el = dict(start=1001, end=4000, kind="provirus", name="p")
    # whole contig: a real boundary on both sides
    r = to_row([el], 1, 6000, 6000, False)[0]
    assert (r["start"], r["end"], r["left_open"], r["right_open"]) == (1001, 4000, False, False)
    # crop cuts the right end
    r = to_row([el], 501, 3000, 6000, False)[0]
    assert (r["start"], r["end"], r["left_open"], r["right_open"]) == (501, 2500, False, True)
    # reversing swaps coordinates and open ends
    r = to_row([el], 501, 3000, 6000, True)[0]
    assert (r["start"], r["end"], r["left_open"], r["right_open"]) == (1, 2000, True, False)
    # element touching the contig start is open there
    r = to_row([dict(el, start=1)], 1, 6000, 6000, False)[0]
    assert r["left_open"] and not r["right_open"]
    # outside the crop: dropped
    assert to_row([el], 4500, 6000, 6000, False) == []


def test_attach_by_contig_id(tmp_path, phage_gbk, second_gbk):
    genomes = [new_genome(phage_gbk), new_genome(second_gbk)]
    unplaced = attach(genomes, read_genomad(write(tmp_path, "x_provirus.tsv", PROVIRUS)))
    assert [e["start"] for e in genomes[0]["elements"]] == [1101]
    assert genomes[1]["elements"] == []
    assert [e["contig"] for e in unplaced] == ["other"]


def test_flank_crops_row_around_element(phage_gbk):
    g = new_genome(phage_gbk, elements=[dict(start=1101, end=4200, kind="provirus", name="p")])
    row = load_genome(g, flank_kb=0.5)
    assert row["length"] == 4700 - 601 + 1
    el = row["elements"][0]
    assert (el["start"], el["end"], el["left_open"], el["right_open"]) == (501, 3600, False, False)


def test_host_genes_are_outside_elements(phage_gbk):
    row = load_genome(new_genome(phage_gbk, elements=[dict(start=1101, end=4200, kind="provirus",
                                                           name="p")]))
    inside = [g["locus"] for g in row["genes"] if in_element(g, row["elements"])]
    assert inside == ["pa_2", "pa_3", "pa_4"]


def test_draw_marks_element_and_host(phage_gbk):
    g = new_genome(phage_gbk, elements=[dict(start=1101, end=4200, kind="provirus", name="p")])
    fig = draw(dict(DEFAULTS, genomes=[g], compare="none"), lambda m: None)
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    legend = [t.get_text() for ax in fig.axes if ax.get_legend() for t in ax.get_legend().get_texts()]
    assert "provirus" in texts
    assert "Provirus" in legend and "Host gene" in legend


def test_cli_with_genomad_table_and_manual_element(tmp_path, phage_gbk, second_gbk):
    out = tmp_path / "mge.svg"
    main([phage_gbk, second_gbk, "-o", str(out), "--compare", "none",
          "--genomad", write(tmp_path, "x_provirus.tsv", PROVIRUS),
          "--element", "2:100-2000:plasmid", "--flank-kb", "1"])
    assert out.exists()
    project = json.load(open(tmp_path / "mge.mobiskua.json"))
    assert project["genomes"][0]["elements"][0]["kind"] == "provirus"
    assert project["genomes"][1]["elements"][0]["kind"] == "plasmid"
    assert project["flank_kb"] == 1


def test_attach_skips_element_given_twice(phage_gbk, tmp_path):
    g = [new_genome(phage_gbk)]
    els = read_genomad(write(tmp_path, "x_provirus.tsv", PROVIRUS)) + \
          read_genomad(write(tmp_path, "x_virus_summary.tsv", VIRUS_SUMMARY))
    attach(g, els)
    assert [(e["start"], e["end"]) for e in g[0]["elements"]] == [(1101, 4200)]


def test_read_gbk_elements_mobile_element_and_prophage(tmp_path):
    from Bio import SeqIO
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from conftest import write_gbk
    from mobiskua.elements import read_gbk_elements
    path = write_gbk(tmp_path / "host.gbk", "host", [(100, 400, 1, dict(product="transposase"))])
    rec = SeqIO.read(path, "genbank")
    rec.features += [
        SeqFeature(FeatureLocation(99, 1300), type="mobile_element",
                   qualifiers={"mobile_element_type": ["insertion sequence:IS5A"]}),
        SeqFeature(FeatureLocation(1299, 1500), type="mobile_element",
                   qualifiers={"mobile_element_type": ["integron"]}),
        SeqFeature(FeatureLocation(1999, 5000), type="misc_feature",
                   qualifiers={"note": ["cryptic prophage CP4-6"]}),
        SeqFeature(FeatureLocation(5100, 5200), type="misc_feature", qualifiers={"note": ["promoter"]}),
    ]
    SeqIO.write(rec, path, "genbank")
    got = [(e["start"], e["end"], e["kind"], e.get("label")) for e in read_gbk_elements(path)]
    assert got == [(100, 1300, "IS", "IS5A"), (1300, 1500, "integron", None),
                   (2000, 5000, "provirus", "CP4-6")]


def test_parse_element_with_label():
    el = parse_element("100-900:IS:IS30A")
    assert (el["start"], el["end"], el["kind"], el["label"]) == (100, 900, "IS", "IS30A")


def test_plain_tables_tsv_csv_and_bed(tmp_path):
    tsv = write(tmp_path, "mine.tsv", "Contig\tStart\tEnd\tType\tName\nc1\t100\t900\tProphage\tphiA\n"
                                      "c2\t5\t50\tinsertion sequence\tIS1\nc3\t1\t10\tweird\t\n")
    got = [(e["contig"], e["start"], e["end"], e["kind"], e.get("label")) for e in read_table(tsv)]
    assert got == [("c1", 100, 900, "provirus", "phiA"), ("c2", 5, 50, "IS", "IS1"),
                   ("c3", 1, 10, "element", None)]
    csv_ = write(tmp_path, "mine.csv", "seq_id,begin,stop\nc1,\"1,000\",2000\n")
    assert [(e["start"], e["end"], e["kind"]) for e in read_table(csv_)] == [(1000, 2000, "element")]
    bed = write(tmp_path, "x.bed", "track name=x\nc1\t99\t900\tTn3\n")
    e = read_table(bed)[0]
    assert (e["contig"], e["start"], e["end"], e["label"]) == ("c1", 100, 900, "Tn3")


def test_plain_table_without_coordinates_explains(tmp_path):
    bad = write(tmp_path, "bad.tsv", "contig\tlength\nc1\t100\n")
    with pytest.raises(ValueError, match="no start, end column"):
        read_table(bad)


# columns as listed in the ISEScan 1.7 README (seqID ... tir)
ISESCAN = ("seqID\tfamily\tcluster\tisBegin\tisEnd\tisLen\tncopy4is\tstart1\tend1\tstart2\tend2\tscore\t"
           "irId\tirLen\tnGaps\torfBegin\torfEnd\tstrand\torfLen\tE-value\tE-value4copy\ttype\tov\ttir\n"
           "phage_a\tIS3\tIS3_183\t1101\t2300\t1200\t2\t1101\t1130\t2271\t2300\t40\t25\t30\t0\t"
           "1180\t2250\t+\t1071\t1e-80\t1e-80\tc\t1\tTGAACCGC:TGAACCGC\n"
           "phage_a\tIS200/IS605\tIS200/IS605_12\t4500\t4900\t401\t1\t0\t0\t0\t0\t0\t0\t0\t0\t"
           "4520\t4880\t-\t361\t1e-20\t1e-20\tp\t1\t-\n")


def test_read_isescan_table(tmp_path):
    from mobiskua.elements import read_isescan
    path = write(tmp_path, "phage_a.fna.tsv", ISESCAN)
    els = read_isescan(path)
    assert els == read_table(path)
    assert [(e["contig"], e["start"], e["end"], e["kind"], e["label"], e["source"]) for e in els] == [
        ("phage_a", 1101, 2300, "IS", "IS3", "ISEScan"),
        ("phage_a", 4500, 4900, "IS", "IS200/IS605 (partial)", "ISEScan")]
    csv_path = write(tmp_path, "phage_a.fna.csv", ISESCAN.replace("\t", ","))
    assert read_table(csv_path) == [dict(e) for e in els]


def test_isescan_option_places_IS_on_rows(tmp_path, phage_gbk):
    out = str(tmp_path / "fig.svg")
    assert main([phage_gbk, "--isescan", write(tmp_path, "phage_a.fna.tsv", ISESCAN),
                 "--compare", "none", "-o", out]) in (0, None)
    cfg = json.load(open(out.replace(".svg", ".mobiskua.json")))
    assert [(e["start"], e["end"], e["label"]) for e in cfg["genomes"][0]["elements"]] == \
           [(1101, 2300, "IS3"), (4500, 4900, "IS200/IS605 (partial)")]


# columns as listed in the MOB-suite 3.x README
MOB_CONTIGS = ("sample_id\tmolecule_type\tprimary_cluster_id\tsecondary_cluster_id\tcontig_id\tsize\tgc\tmd5\t"
               "circularity_status\trep_type(s)\trep_type_accession(s)\trelaxase_type(s)\t"
               "relaxase_type_accession(s)\tmpf_type\tmpf_type_accession(s)\torit_type(s)\torit_accession(s)\t"
               "predicted_mobility\tmash_nearest_neighbor\tmash_neighbor_distance\t"
               "mash_neighbor_identification\trepetitive_dna_id\trepetitive_dna_type\tfiltering_reason\n"
               "s1\tchromosome\t-\t-\tchrom_1\t5000000\t50.1\tx\tnot tested\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\n"
               "s1\tplasmid\tAA474\tAJ123\tphage_a\t6000\t52.0\ty\tcircular\tIncFII\tacc\tMOBF\tacc\tMPF_F\t"
               "acc\t-\t-\tconjugative\tCP1\t0.01\tE. coli\t-\t-\t-\n"
               "s1\tplasmid\tnovel_9f2c\t-\tsmall\t2100\t48.0\tz\tincomplete\t-\t-\t-\t-\t-\t-\t-\t-\t"
               "non-mobilizable\t-\t-\t-\t-\t-\t-\n")
MOB_MGE = ("sample_id\tmolecule_type\tprimary_cluster_id\tsecondary_cluster_id\tcontig_id\tsize\tgc\tmd5\t"
           "mge_id\tmge_acs\tmge_type\tmge_subtype\tmge_length\tmge_start\tmge_end\tcontig_start\tcontig_end\t"
           "length\tsstrand\tqcovhsp\tpident\tevalue\tbitscore\n"
           "s1\tplasmid\tAA474\tAJ123\tphage_a\t6000\t52.0\ty\t101\tX1\tIS\tIS26\t820\t1\t820\t2201\t3020\t"
           "820\tplus\t100\t99.9\t0\t1500\n"
           "s1\tplasmid\tAA474\tAJ123\tphage_a\t6000\t52.0\ty\t202\tX2\tTn\t-\t5000\t1\t900\t4001\t4900\t"
           "900\tminus\t18\t98.0\t0\t1600\n")


def test_read_mob_recon_contig_report(tmp_path):
    from mobiskua.elements import read_mob_recon
    path = write(tmp_path, "contig_report.txt", MOB_CONTIGS)
    els = read_mob_recon(path)
    assert els == read_table(path)
    assert [(e["contig"], e["start"], e["end"], e["kind"], e["label"]) for e in els] == [
        ("phage_a", 1, 6000, "plasmid", "AA474 (IncFII)"), ("small", 1, 2100, "plasmid", "novel plasmid")]


def test_read_mob_recon_mge_report(tmp_path):
    path = write(tmp_path, "mge.report.txt", MOB_MGE)
    assert [(e["contig"], e["start"], e["end"], e["kind"], e["label"], e["source"]) for e in read_table(path)] == [
        ("phage_a", 2201, 3020, "IS", "IS26", "MOB-suite"), ("phage_a", 4001, 4900, "transposon", "Tn", "MOB-suite")]


def test_mob_recon_option_places_plasmid_and_IS(tmp_path, phage_gbk):
    out = str(tmp_path / "fig.svg")
    main([phage_gbk, "--mob-recon", write(tmp_path, "contig_report.txt", MOB_CONTIGS),
          "--mob-recon", write(tmp_path, "mge.report.txt", MOB_MGE), "--compare", "none", "-o", out])
    cfg = json.load(open(out.replace(".svg", ".mobiskua.json")))
    assert [(e["kind"], e["start"], e["end"]) for e in cfg["genomes"][0]["elements"]] == \
           [("plasmid", 1, 6000), ("IS", 2201, 3020), ("transposon", 4001, 4900)]


def test_genome_column_keeps_same_named_contigs_apart(tmp_path):
    from conftest import write_gbk
    from mobiskua.config import new_genome
    from mobiskua.elements import attach, read_table
    a = write_gbk(tmp_path / "27P.gbff", "contig_2", [], length=3000, seed=1)
    b = write_gbk(tmp_path / "29P.gbff", "contig_2", [], length=3000, seed=2)
    t = tmp_path / "el.tsv"
    t.write_text("genome\tcontig\tstart\tend\tkind\tlabel\n27P\tcontig_2\t100\t900\ttransposon\tTn7\n"
                 "29P.gbff\tcontig_2\t200\t800\tIS\tIS2\n")
    genomes = [new_genome(a), new_genome(b)]
    assert attach(genomes, read_table(str(t))) == []
    assert [e["label"] for e in genomes[0]["elements"]] == ["Tn7"]
    assert [e["label"] for e in genomes[1]["elements"]] == ["IS2"]
    assert "genome" not in genomes[0]["elements"][0]
