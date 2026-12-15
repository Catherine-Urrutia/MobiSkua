import random
import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO


def write_gbk(path, name, genes, length=6000, seed=0):
    """genes: (start, end, strand, qualifiers) with 0-based half-open coordinates."""
    rng = random.Random(seed)
    rec = SeqRecord(Seq("".join(rng.choice("ACGT") for _ in range(length))), id=name, name=name,
                    description="synthetic test genome", annotations={"molecule_type": "DNA"})
    for start, end, strand, quals in genes:
        rec.features.append(SeqFeature(FeatureLocation(start, end, strand=strand), type="CDS",
                                       qualifiers={k: [v] for k, v in quals.items()}))
    SeqIO.write(rec, str(path), "genbank")
    return str(path)


@pytest.fixture
def phage_gbk(tmp_path):
    return write_gbk(tmp_path / "phage_a.gbk", "phage_a", [
        (100, 1000, 1, dict(locus_tag="pa_1", product="terminase large subunit",
                            note="PHROG category: head and packaging")),
        (1200, 2100, -1, dict(locus_tag="pa_2", gene="cysH", product="PAPS reductase", amg="cysH",
                              note="PHROG category: moron, auxiliary metabolic gene and host takeover")),
        (2300, 3000, 1, dict(locus_tag="pa_3", product="hypothetical protein",
                             note="PHROG category: unknown function")),
        (3200, 4100, 1, dict(locus_tag="pa_4", product="integrase",
                             note="PHROG category: integration and excision")),
    ])


@pytest.fixture
def second_gbk(tmp_path):
    return write_gbk(tmp_path / "phage_b.gbk", "phage_b", [
        (500, 1400, 1, dict(locus_tag="pb_1", gene="cysH", product="PAPS reductase",
                            note="PHROG category: moron, auxiliary metabolic gene and host takeover")),
        (1600, 2600, 1, dict(locus_tag="pb_2", product="major tail protein", note="PHROG category: tail")),
    ], length=4000, seed=1)
