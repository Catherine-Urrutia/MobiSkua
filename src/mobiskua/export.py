"""Tables and sequences behind a figure: the genes drawn (with the element each one lies in),
the BLAST hits drawn as bands, and the CDS as protein and nucleotide FASTA.

Coordinates are 1-based and inclusive on the original contig, whatever the crop or reversal of
the row, so they can be looked up in the GenBank file or the detector table.
"""
import csv, os, warnings

from Bio import BiopythonWarning

from .genbank import crop_range, load_genome, locus_tag, matches, phrog_category, \
    category_from_product, names, span, split_keys, row_name
from .families import DEFAULT_COVERAGE, DEFAULT_IDENTITY, families, presence_table, shared_matrix
from .homology import compare
from .records import get_record

SCOPES = ("all", "elements", "highlighted")
WHAT = ("genes", "families", "blast", "faa", "fna")

GENE_COLUMNS = ["row", "genome", "contig", "element", "element_kind", "locus_tag", "gene", "product",
                "phrog_category", "category_from_product", "start", "end", "strand", "length_bp",
                "length_aa", "amg", "highlighted", "family"]

BLAST_COLUMNS = ["program", "query_row", "query_genome", "query_contig", "query_start", "query_end",
                 "query_genes", "subject_row", "subject_genome", "subject_contig", "subject_start",
                 "subject_end", "subject_genes", "strand", "identity", "alignment_length", "evalue",
                 "bitscore"]


def element_id(el):
    return el.get("label") or el.get("name") or f"{el['kind']}:{el['start']}-{el['end']}"


def innermost(elements, start, end):
    """The smallest element holding the gene's midpoint (an IS inside a prophage wins), or None."""
    mid = (start + end) / 2
    inside = [el for el in elements if el["start"] - 1 <= mid <= el["end"]]
    return min(inside, key=lambda el: el["end"] - el["start"], default=None)


def protein(f, rec):
    """The annotator's /translation, else the CDS translated with its /transl_table (default 11)."""
    if f.qualifiers.get("translation"):
        return f.qualifiers["translation"][0]
    table = f.qualifiers.get("transl_table", ["11"])[0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", BiopythonWarning)
        try:
            aa = f.translate(rec.seq, table=table, cds=True)
        except Exception:            # partial or pseudo gene: translate it as it is
            aa = f.translate(rec.seq, table=table, cds=False)
    return str(aa).rstrip("*")


def genes(cfg, scope="all"):
    """One dict per CDS drawn in the figure, with its sequences under 'nt' and 'aa'."""
    if scope not in SCOPES:
        raise ValueError(f"Unknown scope '{scope}'; use one of {', '.join(SCOPES)}.")
    keys = split_keys(cfg.get("highlight", ""))
    out = []
    for i, g in enumerate(cfg["genomes"], 1):
        rec = get_record(g["file"], g.get("record"))
        cs, ce = crop_range(g, len(rec), cfg.get("flank_kb"))
        name = row_name(g, rec)
        els = g.get("elements") or []
        for f in rec.features:
            if f.type != "CDS":
                continue
            s, e = span(f)
            if s < cs - 1 or e > ce:
                continue
            q = f.qualifiers
            get = lambda k: q.get(k, [""])[0]
            gene, product = names(q)
            d = dict(locus=locus_tag(q), gene=gene, product=product, amg=get("amg"))
            hl = bool(matches(d, keys)) if keys else False
            hl = hl or bool(cfg.get("highlight_amg", True) and d["amg"])
            el = innermost(els, s, e)
            if scope == "elements" and el is None or scope == "highlighted" and not hl:
                continue
            nt = str(f.extract(rec.seq))
            aa = protein(f, rec)
            out.append(dict(row=i, genome=name, contig=rec.id,
                            element=element_id(el) if el else "", element_kind=el["kind"] if el else "",
                            locus_tag=d["locus"], gene=d["gene"], product=d["product"],
                            phrog_category=phrog_category(q) or "",
                            category_from_product=category_from_product(d["product"], d["gene"]),
                            start=s + 1, end=e, strand="+" if (f.location.strand or 1) >= 0 else "-",
                            length_bp=len(nt), length_aa=len(aa), amg=d["amg"],
                            highlighted="yes" if hl else "", nt=nt, aa=aa))
    return out


def to_contig(row, a, b):
    """Row coordinates (0-based, half-open, after crop and reversal) -> 1-based contig start, end."""
    cs, ce = row["crop"]
    if row["reversed"]:
        L = ce - cs + 1
        a, b = L - b, L - a
    return cs + a, cs + b - 1


def overlapping(row, a, b):
    """Genes of a row (row coordinates) that overlap a..b, by locus_tag or name."""
    return ",".join(g["locus"] or g["gene"] for g in row["genes"] if g["start"] < b and a < g["end"])


def blast_hits(cfg, log=print):
    """The hits drawn as bands between neighbouring rows, after the identity and length filters."""
    if cfg["compare"] not in ("tblastx", "blastn"):
        return []
    from .tree import layout
    order, _ = layout(cfg, log)        # neighbours as drawn: a tree may reorder the rows
    rows = [load_genome(cfg["genomes"][k], cfg.get("flank_kb")) for k in order]
    out = []
    for i in range(len(rows) - 1):
        a, b = rows[i], rows[i + 1]
        if a["group"] != b["group"] and not cfg["between_groups"]:
            continue
        log(f"{cfg['compare']}: {a['name']} vs {b['name']} ...")
        for h in sorted(compare(a, b, cfg), key=lambda h: h.q_start):
            qs, qe = to_contig(a, h.q_start, h.q_end)
            ss, se = to_contig(b, h.s_start, h.s_end)
            # inverted is relative to the drawn rows; flip it back for reversed rows
            opposite = h.inverted != (a["reversed"] != b["reversed"])
            out.append(dict(program=cfg["compare"], query_row=order[i] + 1, query_genome=a["name"],
                            query_contig=a["contig"], query_start=qs, query_end=qe,
                            query_genes=overlapping(a, h.q_start, h.q_end),
                            subject_row=order[i + 1] + 1, subject_genome=b["name"], subject_contig=b["contig"],
                            subject_start=ss, subject_end=se,
                            subject_genes=overlapping(b, h.s_start, h.s_end),
                            strand="opposite" if opposite else "same", identity=h.identity,
                            alignment_length=h.length, evalue=h.evalue, bitscore=h.bitscore))
    return out


def write_tsv(path, rows, columns):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, columns, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def write_fasta(path, gene_list, key):
    """key: 'aa' or 'nt'. Headers: >locus_tag product [genome=...] [element=...] [location=...]"""
    seen = set()
    with open(path, "w", encoding="utf-8") as fh:
        for n, g in enumerate(gene_list, 1):
            gid = g["locus_tag"] or f"{g['genome']}_{n}"
            if gid in seen:                       # the same genome drawn twice
                gid = f"{gid}_row{g['row']}"
            seen.add(gid)
            desc = " ".join(x for x in [g["gene"], g["product"]] if x)
            tags = f"[genome={g['genome']}]" + (f" [element={g['element']}]" if g["element"] else "") + \
                   f" [location={g['contig']}:{g['start']}..{g['end']}({g['strand']})]"
            seq = g[key]
            fh.write(f">{gid} {desc} {tags}\n" if desc else f">{gid} {tags}\n")
            fh.write("".join(seq[k:k + 60] + "\n" for k in range(0, len(seq), 60)))


def export(cfg, prefix, scope="all", what=WHAT, log=print):
    """Write <prefix>_genes.tsv, <prefix>_families.tsv and <prefix>_shared.tsv (comparative
    tables of homologous gene families), <prefix>_blast.tsv, <prefix>_cds.faa and <prefix>_cds.fna
    (those named in what). Returns the paths written."""
    if not cfg["genomes"]:
        raise ValueError("No genomes loaded.")
    folder = os.path.dirname(os.path.abspath(prefix))
    os.makedirs(folder, exist_ok=True)
    written = []
    if {"genes", "families", "faa", "fna"} & set(what):
        gl = genes(cfg, scope)
        if "families" in what and gl:
            try:
                fams = families(gl, cfg.get("family_identity", DEFAULT_IDENTITY),
                                cfg.get("family_coverage", DEFAULT_COVERAGE), log)
            except RuntimeError as e:
                log(f"Note: no comparative tables. {e}")
            else:
                for path, (rows, cols) in [(prefix + "_families.tsv", presence_table(fams, gl)),
                                           (prefix + "_shared.tsv", shared_matrix(fams, gl))]:
                    write_tsv(path, rows, cols)
                    written.append(path)
        for kind, suffix in [("genes", "_genes.tsv"), ("faa", "_cds.faa"), ("fna", "_cds.fna")]:
            if kind not in what:
                continue
            path = prefix + suffix
            if kind == "genes":
                write_tsv(path, gl, GENE_COLUMNS)
            else:
                write_fasta(path, gl, "aa" if kind == "faa" else "nt")
            written.append(path)
        if not gl:
            log(f"Note: no genes to export with scope '{scope}'.")
    if "blast" in what:
        if cfg["compare"] in ("tblastx", "blastn"):
            path = prefix + "_blast.tsv"
            write_tsv(path, blast_hits(cfg, log), BLAST_COLUMNS)
            written.append(path)
        else:
            log("Note: comparison is off, so there is no BLAST table to export.")
    log("Exported: " + ", ".join(os.path.basename(p) for p in written))
    return written
