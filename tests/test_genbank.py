from mobiskua.config import new_genome
from mobiskua.genbank import count_cds, load_genome, matches, subtitle


def test_load_genome_reads_cds_and_phrog(phage_gbk):
    row = load_genome(new_genome(phage_gbk))
    assert row["name"] == "phage_a"
    assert row["length"] == 6000
    assert len(row["genes"]) == 4 == count_cds(phage_gbk)
    g = row["genes"][1]
    assert (g["start"], g["end"], g["strand"]) == (1200, 2100, -1)
    assert g["category"] == "moron, auxiliary metabolic gene and host takeover"
    assert g["amg"] == "cysH"


def test_region_and_reverse(phage_gbk):
    row = load_genome(new_genome(phage_gbk, start=1001, end=3000, reverse=True))
    assert row["length"] == 2000
    assert row["reversed"]
    # pa_2 (1200-2100, minus strand) becomes 900-1800 after cropping and plus strand after reversing
    g = next(g for g in row["genes"] if g["locus"] == "pa_2")
    assert g["strand"] == 1
    assert (g["start"], g["end"]) == (2000 - 1100, 2000 - 200)


def test_matches_whole_word_and_locus(phage_gbk):
    genes = load_genome(new_genome(phage_gbk))["genes"]
    assert matches(genes[1], ["cysH"]) == "cysH"
    assert matches(genes[1], ["cys"]) is None          # no partial-word matches
    assert matches(genes[0], ["pa_1"]) == "pa_1"
    assert matches(genes[0], ["TERMINASE"]) == "TERMINASE"


def test_subtitle_species_in_italics(phage_gbk):
    row = load_genome(new_genome(phage_gbk, species="Poa annua"))
    math, plain = subtitle(row)
    assert plain == "Poa annua · 6.0 kb"
    assert math.startswith("$\\it{Poa\\,annua}$")


def test_category_from_product():
    from mobiskua.genbank import category_from_product
    assert category_from_product("site-specific integrase") == "integration and excision"
    assert category_from_product("IS3 family transposase") == "integration and excision"
    assert category_from_product("phage portal protein") == "head and packaging"
    assert category_from_product("phage tail tape measure protein") == "tail"
    assert category_from_product("hypothetical protein") == "unknown function"
    assert category_from_product("") == "unknown function"
    assert category_from_product("ABC transporter permease") == "other"
