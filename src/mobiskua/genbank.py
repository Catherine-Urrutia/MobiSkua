"""Reading genomes from GenBank."""
import os, re

from .elements import to_row
from .palettes import CATEGORIES
from .records import get_record, records


# product keywords -> category, for annotations without PHROG (NCBI PGAP, Prokka, Bakta, DFAST,
# RAST); checked in order, the first match wins. Plasmid and conjugation genes get categories of
# their own, as PHROG has none for them.
PRODUCT_RULES = [
    ("integration and excision", r"integrase|excisionase|\bxis\b|transposase|serine recombinase|"
                                 r"tyrosine[- ]type recombinase|site-specific recombinase|resolvase|"
                                 r"invertase|mobile element protein|insertion element|\bis\d+ family"),
    ("conjugation and mobilization", r"relaxase|mobili[sz]ation protein|\bmob[a-z]\b|conjugal|"
                                     r"conjugative|conjugation|type iv secretion|\bt4ss\b|"
                                     r"\btr[ab][a-z]\b|\bvirb\d+|\bvird4\b|coupling protein"),
    # only plasmid-specific words: phages (lambda O) and chromosomes (DnaA) also have replication
    # initiators
    ("plasmid replication and maintenance", r"^(?!.*chromosom).*(plasmid|\brep[abc]\b|partition protein|"
                                            r"\bpar[abm]\b)"),
    ("antimicrobial resistance", r"beta-lactamase|aminoglycoside|streptothricin|dihydrofolate reductase|"
                                 r"dihydropteroate synthase|tetracycline|chloramphenicol|florfenicol|"
                                 r"quaternary ammonium|bleomycin|fosfomycin|macrolide|quinolone resistance|"
                                 r"antibiotic resistance"),
    ("connector", r"head[- ]tail|connector|adaptor|neck|stopper|tail terminator"),
    ("head and packaging", r"terminase|portal|capsid|prohead|head|scaffold"),
    ("tail", r"tail|baseplate|tape[- ]measure|fib(er|re)"),
    ("lysis", r"holin|endolysin|lysin\b|lysozyme|spanin|lysis protein"),
    ("transcription regulation", r"transcriptional|repressor|regulator|helix-turn-helix|sigma factor|"
                                 r"\bxre\b|\bcro\b"),
    ("DNA, RNA and nucleotide metabolism", r"dna polymerase|primase|helicase|ligase|nuclease|"
                                           r"single-stranded dna-binding|recombinase|\brec[a-z]\b|"
                                           r"methyltransferase|ribonucleotide|thymidylate|dutpase|rusa|"
                                           r"holliday|replication|rnase|ribonuclease"),
    ("moron, auxiliary metabolic gene and host takeover", r"toxin|superinfection|anti-?restriction|"
                                                          r"anti-?crispr"),
    ("unknown function", r"hypothetical|uncharacteri[sz]ed|unknown function|^duf\d+|"
                         r"^(\S+ )?domain-containing protein$|^(putative |predicted )?protein$|"
                         r"^(putative |predicted )?(pro)?phage protein$"),
]


# gene symbol -> category, for annotations that give only a name (SnapGene/Benchling /label)
GENE_RULES = [
    ("integration and excision", r"^(tnp|tns|tni|ist|intI|int$|xis|rci|res[DT]?$|ins[A-Z]|tnpR|tnpA)"),
    ("conjugation and mobilization", r"^(tra|trb|trw|pil|mob|nik|vir[BD]|eex|icm|excA)"),
    ("plasmid replication and maintenance", r"^(rep|par[ABFMR]|psi[AB]|ardA|ssb|imp[ABC]|ccd|stb|copG|pnd)"),
    ("antimicrobial resistance", r"^(bla|aad|aac|aph|ant\(|sat\d|dfr|sul\d|tet|flo|cat[AB]?\d|cml|qac|erm|"
                                 r"mph|qnr|str[AB])"),
]


def category_from_gene(gene):
    for cat, pattern in GENE_RULES:
        if re.search(pattern, gene or ""):
            return cat
    return None


def category_from_product(product, gene=""):
    p = (product or "").strip().lower()
    if not p:
        return category_from_gene(gene) or "unknown function"
    for cat, pattern in PRODUCT_RULES:
        if re.search(pattern, p):
            return cat
    return "other"


def count_cds(path, record=None):
    return sum(f.type == "CDS" for f in get_record(path, record).features)


def phrog_category(q):
    """PHROG category written by Pharokka/Phold in /note or /function; None for other annotators."""
    m = re.search(r"PHROG category:\s*([^;]+)", " ".join(q.get("note", [])))
    if m:
        return m.group(1).strip()
    f = q.get("function", [""])[0].replace("function:", "").strip()
    return f if f.lower() in {c.lower() for c in CATEGORIES} else None


def names(q):
    """(gene, product). Without both, the /label of SnapGene or Benchling exports ("tnp CDS") gives the
    gene when it looks like a symbol, else the product."""
    gene, product = q.get("gene", [""])[0], q.get("product", [""])[0]
    if not gene and not product:
        label = re.sub(r"\s+(CDS|gene)$", "", q.get("label", [""])[0]).strip()
        if label and label not in ("CDS", "gene"):
            if re.fullmatch(r"[A-Za-z][\w()'\-.]{0,15}", label):
                gene = label
            else:
                product = label
    return gene, product


def locus_tag(q):
    """/locus_tag, or the feature id of annotators that write none (RAST: /db_xref="RAST2:fig|...")."""
    if q.get("locus_tag"):
        return q["locus_tag"][0]
    for x in q.get("db_xref", []):
        if x.startswith(("RAST2:", "SEED:")):
            return x.split(":", 1)[1]
    return q.get("protein_id", [""])[0]


def span(f):
    """0-based start and end of a feature. A gene across the origin of a circular record
    (join(4641500..4641652,1..200)) is drawn by its longest part."""
    loc = f.location
    parts = getattr(loc, "parts", [loc])
    if len(parts) > 1 and int(loc.end) - int(loc.start) > 2 * len(loc) + 100:
        loc = max(parts, key=len)
    return int(loc.start), int(loc.end)


def crop_range(g, full, flank_kb=None):
    """1-based inclusive part of the record that is drawn: the region given, or the elements
    ± flank_kb, or the whole record."""
    els = g.get("elements") or []
    start, end = g.get("start"), g.get("end")
    if not (start or end) and flank_kb is not None and els:
        flank = int(float(flank_kb) * 1000)
        start = max(1, min(e["start"] for e in els) - flank)
        end = min(full, max(e["end"] for e in els) + flank)
    return (int(start) if start else 1), (int(end) if end else full)


def load_genome(g, flank_kb=None):
    """One row of the figure: the (optionally cropped and reversed) record, its CDS and its MGEs.

    With flank_kb and no explicit region, the row is cropped to its elements ± flank_kb."""
    rec = get_record(g["file"], g.get("record"))
    full = len(rec)
    els = g.get("elements") or []
    contig = rec.id
    crop_start, crop_end = crop_range(g, full, flank_kb)
    if (crop_start, crop_end) != (1, full):
        rec = rec[crop_start - 1:crop_end]
    if g.get("reverse"):
        rec = rec.reverse_complement(id=True, name=True, description=True, features=True,
                                     annotations=True)
    genes = []
    for f in rec.features:
        if f.type != "CDS":
            continue
        q = f.qualifiers
        get = lambda k: q.get(k, [""])[0]
        colour = None
        nums = get("colour").split() or get("color").split()
        if len(nums) == 3:
            colour = tuple(int(n) / 255 for n in nums)
        start, end = span(f)
        gene, product = names(q)
        genes.append(dict(start=start, end=end,
                          strand=f.location.strand or 1, locus=locus_tag(q), gene=gene,
                          product=product, amg=get("amg"), category=phrog_category(q),
                          product_category=category_from_product(product, gene), colour=colour))
    name = row_name(g, rec)
    return dict(name=name, length=len(rec.seq), genes=genes, seq=str(rec.seq),
                reversed=bool(g.get("reverse")), species=(g.get("species") or "").strip(),
                group=(g.get("group") or "").strip(), contig=contig, crop=(crop_start, crop_end),
                elements=to_row(els, crop_start, crop_end, full, bool(g.get("reverse"))))


def row_name(g, rec):
    """Name of a row: the one given, else the contig id (multi-record files) or the file name."""
    return g.get("name") or (rec.id if g.get("record") or len(records(g["file"])) > 1
                             else os.path.splitext(os.path.basename(g["file"]))[0])


def split_keys(text):
    """'cysH, phoH;psbA' -> ['cysH', 'phoH', 'psbA']"""
    return [k.strip() for k in re.split(r"[,;\s]+", text or "") if k.strip()]


def subtitle(row):
    """Line under the row name: species in italics · length · reversed. Returns (mathtext, plain)."""
    rest = f"{row['length'] / 1000:.1f} kb" + (" · reversed" if row["reversed"] else "")
    if not row["species"]:
        return rest, rest
    # only the binomial in italics; a strain or isolate after it stays upright (E. coli K-12)
    words = row["species"].split()
    sp = re.sub(r"([\\$_{}^%#&~])", r"\\\1", " ".join(words[:2])).replace(" ", r"\,")
    strain = " ".join(words[2:])
    return (f"$\\it{{{sp}}}$" + (f" {strain}" if strain else "") + f" · {rest}",
            f"{row['species']} · {rest}")


def matches(gene, keys):
    """The key found as a whole word in gene/product/amg/locus_tag, or None."""
    text = " ".join([gene["gene"], gene["product"], gene["amg"], gene["locus"]])
    for k in keys:
        if k == gene["locus"] or re.search(r"(?<![A-Za-z0-9])" + re.escape(k) + r"(?![A-Za-z0-9])",
                                           text, re.I):
            return k
    return None
