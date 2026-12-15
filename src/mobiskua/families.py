"""Families of homologous genes across the rows of a figure, for a comparative table.

All proteins are compared with each other by blastp. Two genes are linked when their hit passes
the identity threshold and covers enough of both proteins; a family is a set of genes linked
directly or through others (single linkage). Families are numbered in the order they first
appear, top row first and left to right.
"""
import hashlib, os, re, shutil, tempfile
from collections import Counter

from .homology import BLAST_HELP, CACHE, blast_exe, run_blast

DEFAULT_IDENTITY, DEFAULT_COVERAGE = 30.0, 50.0


def blastp_pairs(proteins, evalue=1e-5):
    """All-against-all blastp. proteins: list of aa strings. Returns (i, j, identity, alignment
    length) for i != j, with indices into proteins. Cached on disk."""
    for prog in ("blastp", "makeblastdb"):
        if not blast_exe(prog):
            raise RuntimeError(f"{prog} is needed for gene families and was not found. {BLAST_HELP}")
    os.makedirs(CACHE, exist_ok=True)
    key = hashlib.md5(("blastp|%g|" % evalue + "|".join(proteins)).encode()).hexdigest()[:20]
    out = os.path.join(CACHE, key + ".blastp.tsv")
    if not os.path.exists(out):
        with tempfile.TemporaryDirectory() as tmp:
            with open(os.path.join(tmp, "p.faa"), "w", encoding="ascii", errors="replace") as fh:
                for i, p in enumerate(proteins):
                    fh.write(f">{i}\n{p or 'X'}\n")
            run_blast(["makeblastdb", "-in", "p.faa", "-dbtype", "prot", "-out", "db"], tmp)
            run_blast(["blastp", "-query", "p.faa", "-db", "db", "-evalue", str(evalue),
                       "-outfmt", "6 qseqid sseqid pident length", "-max_target_seqs",
                       str(max(len(proteins), 1)), "-out", "hits.tsv"], tmp)
            shutil.move(os.path.join(tmp, "hits.tsv"), out + ".tmp")
        os.replace(out + ".tmp", out)
    pairs = []
    with open(out, encoding="utf-8") as fh:
        for line in fh:
            q, s, pid, length = line.split("\t")
            if q != s:
                pairs.append((int(q), int(s), float(pid), int(length)))
    return pairs


def families(genes, identity=DEFAULT_IDENTITY, coverage=DEFAULT_COVERAGE, log=print):
    """Give each gene dict (from export.genes) a 'family' (F001, F002...). Returns the families as
    a list of dicts: id, name, members (the gene dicts)."""
    if not genes:
        return []
    log(f"blastp: {len(genes)} proteins against each other ...")
    parent = list(range(len(genes)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    lens = [max(len(g["aa"]), 1) for g in genes]
    for i, j, pid, length in blastp_pairs([g["aa"] for g in genes]):
        if pid >= identity and 100 * length / lens[i] >= coverage and 100 * length / lens[j] >= coverage:
            parent[root(i)] = root(j)
    order = {}                                  # root -> family index, by first appearance
    for i in range(len(genes)):
        order.setdefault(root(i), len(order))
    width = max(3, len(str(len(order))))
    fams = [dict(id=f"F{k + 1:0{width}d}", members=[]) for k in range(len(order))]
    for i, g in enumerate(genes):
        f = fams[order[root(i)]]
        g["family"] = f["id"]
        f["members"].append(g)
    for f in fams:
        f["name"] = family_name(f["members"])
    return fams


def family_name(members):
    """The commonest gene name, else the commonest informative product."""
    names = Counter(g["gene"] for g in members if g["gene"])
    if names:
        return names.most_common(1)[0][0]
    products = Counter(g["product"] for g in members
                       if g["product"] and not re.search(r"hypothetical|uncharacteri[sz]ed", g["product"], re.I))
    if products:
        return products.most_common(1)[0][0]
    return members[0]["product"] or "hypothetical protein"


def genome_labels(genes):
    """Column name for each row: its genome name, with the row number when two rows share it."""
    rows = sorted({(g["row"], g["genome"]) for g in genes})
    count = Counter(name for _, name in rows)
    return {r: (name if count[name] == 1 else f"{name} (row {r})") for r, name in rows}


def presence_table(fams, genes):
    """Rows for the families table and its column names: one column per genome with the genes of
    the family there (locus_tags), and how many genomes carry it."""
    labels = genome_labels(genes)
    cols = [labels[r] for r in sorted(labels)]
    out = []
    for f in fams:
        by_row = {}
        for g in f["members"]:
            by_row.setdefault(g["row"], []).append(g["locus_tag"] or g["gene"] or "+")
        cats = Counter(g["phrog_category"] or g["category_from_product"] for g in f["members"])
        kinds = sorted({g["element_kind"] for g in f["members"] if g["element_kind"]})
        d = dict(family=f["id"], name=f["name"], category=cats.most_common(1)[0][0],
                 element_kinds=",".join(kinds), genomes=len(by_row), genes=len(f["members"]),
                 core="yes" if len(by_row) == len(labels) else "")
        for r, label in labels.items():
            d[label] = ",".join(by_row.get(r, []))
        out.append(d)
    return out, ["family", "name", "category", "element_kinds", "genomes", "genes", "core"] + cols


def shared_matrix(fams, genes):
    """Genome x genome: number of families both carry (the diagonal: families in the genome)."""
    labels = genome_labels(genes)
    rows = sorted(labels)
    sets = {r: {f["id"] for f in fams if any(g["row"] == r for g in f["members"])} for r in rows}
    out = []
    for a in rows:
        d = {"genome": labels[a]}
        for b in rows:
            d[labels[b]] = len(sets[a] & sets[b])
        out.append(d)
    return out, ["genome"] + [labels[r] for r in rows]
