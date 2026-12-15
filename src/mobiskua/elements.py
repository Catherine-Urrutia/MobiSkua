"""Mobile genetic elements on their contigs: where each one starts and ends.

Coordinates are 1-based and inclusive, as in geNomad and CheckV. An element is a dict:
contig, start, end, kind (provirus, virus, plasmid, IS, transposon, integron or element), name,
source and, for elements read from GenBank, a short label drawn under the element (e.g. IS5A).
"""
import csv, os, re

from .records import fasta_names, ids, get_record, parts, records, seq_key

KINDS = ("provirus", "virus", "plasmid", "IS", "transposon", "integron", "element")


def element(contig, start, end, kind="element", name="", source="", label=""):
    if kind not in KINDS:
        raise ValueError(f"Unknown element kind '{kind}'; use one of {', '.join(KINDS)}.")
    start, end = int(start), int(end)
    if start > end:
        start, end = end, start
    el = dict(contig=contig, start=start, end=end, kind=kind, name=name or contig, source=source)
    if label:
        el["label"] = label
    return el


def _rows(path):
    with open(path, newline="", encoding="utf-8-sig", errors="replace") as fh:
        lines = [l for l in fh if not l.startswith("#")]    # IntegronFinder writes '# cmd: ...'
    return list(csv.DictReader(lines, delimiter="\t"))


def read_genomad(path):
    """Elements from a geNomad table: *_provirus.tsv, *_virus_summary.tsv or *_plasmid_summary.tsv."""
    rows = _rows(path)
    cols = set(rows[0]) if rows else set()
    src = "geNomad"
    out = []
    if {"source_seq", "start", "end"} <= cols:                # find_proviruses/*_provirus.tsv
        for r in rows:
            out.append(element(r["source_seq"], r["start"], r["end"], "provirus", r["seq_name"], src))
    elif "coordinates" in cols:                               # summary/*_virus_summary.tsv
        for r in rows:
            if r["topology"] == "Provirus":
                contig = r["seq_name"].split("|", 1)[0]
                s, e = r["coordinates"].split("-")
                out.append(element(contig, s, e, "provirus", r["seq_name"], src))
            else:
                out.append(element(r["seq_name"], 1, r["length"], "virus", r["seq_name"], src))
    elif "plasmid_score" in cols:                             # summary/*_plasmid_summary.tsv
        for r in rows:
            out.append(element(r["seq_name"], 1, r["length"], "plasmid", r["seq_name"], src))
    elif rows:
        raise ValueError(f"{os.path.basename(path)} is not a geNomad provirus, virus or plasmid table.")
    return out


def read_checkv(path):
    """Viral regions of CheckV proviruses (contamination.tsv)."""
    out = []
    for r in _rows(path):
        if r.get("provirus") != "Yes":
            continue
        types = r["region_types"].split(",")
        coords = r["region_coords_bp"].split(",")
        viral = [c for t, c in zip(types, coords) if t == "viral"]
        for i, c in enumerate(viral):
            s, e = c.split("-")
            name = r["contig_id"] + (f"|viral_{i + 1}" if len(viral) > 1 else "")
            out.append(element(r["contig_id"], s, e, "provirus", name, "CheckV"))
    return out


def read_isescan(path):
    """Insertion sequences predicted by ISEScan: its per-genome table (<genome>.fna.tsv, or the
    comma-separated .csv). Each IS copy is labelled by its family; partial copies (type p)
    are marked as such."""
    with open(path, newline="", encoding="utf-8-sig", errors="replace") as fh:
        head = fh.readline()
        fh.seek(0)
        rows = list(csv.DictReader(fh, delimiter="\t" if "\t" in head else ","))
    cols = set(rows[0]) if rows else set()
    if rows and not {"seqID", "family", "isBegin", "isEnd"} <= cols:
        raise ValueError(f"{os.path.basename(path)} is not an ISEScan table (.tsv or .csv).")
    out = []
    for r in rows:
        family = r["family"].strip()
        label = "new IS" if family == "new" else family
        if r.get("type", "").strip() == "p":
            label += " (partial)"
        name = f"{r['seqID']}|{r.get('cluster') or family}_{r['isBegin']}"
        out.append(element(r["seqID"], r["isBegin"], r["isEnd"], "IS", name, "ISEScan", label))
    return out


# IntegronFinder's own words for what it found, kept as the element's label
_IF_TYPES = {"complete": "complete", "in0": "In0", "calin": "CALIN"}


def read_integronfinder(path):
    """Integrons found by IntegronFinder 2: its <replicon>.integrons table, which holds one row per
    element of each integron (the integrase, its promoters, the attC sites and the cassettes).

    The rows of one integron become one element, from its first base to its last, labelled with
    IntegronFinder's type: complete (integrase and attC sites), In0 (integrase without cassettes) or
    CALIN (cassettes without integrase). Columns are read by name, so the alphabetically sorted
    tables that IntegronFinder writes when several replicons are merged are read just as well.
    """
    rows = _rows(path)
    cols = set(rows[0]) if rows else set()
    if rows and not {"ID_integron", "ID_replicon", "pos_beg", "pos_end"} <= cols:
        raise ValueError(f"{os.path.basename(path)} is not an IntegronFinder .integrons table.")
    spans = {}
    for r in rows:
        try:
            beg, end = int(r["pos_beg"]), int(r["pos_end"])
        except (TypeError, ValueError):
            continue                                  # a row without coordinates (NA)
        key = (r["ID_replicon"], r["ID_integron"])     # ID_integron repeats on every replicon
        lo, hi, kinds = spans.get(key, (beg, end, []))
        kinds.append((r.get("type") or "").strip())
        spans[key] = (min(lo, beg), max(hi, end), kinds)
    out = []
    for (contig, name), (lo, hi, kinds) in spans.items():
        t = next((k for k in kinds if k), "")
        out.append(element(contig, lo, hi, "integron", f"{contig}|{name}", "IntegronFinder",
                           _IF_TYPES.get(t.lower(), t)))
    return out


_MOB_KINDS = {"is": "IS", "iscr": "IS", "insertion sequence": "IS", "tn": "transposon",
              "transposon": "transposon", "composite transposon": "transposon", "integron": "integron",
              "integrase": "integron", "ice": "element"}


def read_mob_recon(path):
    """Output of MOB-suite mob_recon: contig_report.txt (each plasmid contig as a whole-contig
    plasmid element, labelled by MOB-cluster and replicon type) or mge.report.txt (BLAST hits of
    IS, transposons and other repetitive elements on the contigs, labelled by subtype)."""
    rows = _rows(path)
    cols = set(rows[0]) if rows else set()
    src, out = "MOB-suite", []
    if {"mge_type", "contig_id", "contig_start", "contig_end"} <= cols:       # mge.report.txt
        for r in rows:
            kind = _MOB_KINDS.get(r["mge_type"].strip().lower(), "element")
            label = next((r.get(c, "").strip() for c in ("mge_subtype", "mge_type", "mge_id")
                          if r.get(c, "").strip() not in ("", "-")), "")
            out.append(element(r["contig_id"], r["contig_start"], r["contig_end"], kind,
                               f"{r['contig_id']}|{r.get('mge_id') or label}_{r['contig_start']}", src, label))
    elif {"molecule_type", "contig_id", "size"} <= cols:                      # contig_report.txt
        for r in rows:
            if r["molecule_type"].strip().lower() != "plasmid":
                continue
            cluster = r.get("primary_cluster_id", "").strip()
            label = "novel plasmid" if cluster.startswith("novel_") or cluster in ("", "-") else cluster
            rep = r.get("rep_type(s)", "").strip()
            if rep not in ("", "-"):
                label += f" ({rep})"
            out.append(element(r["contig_id"], 1, r["size"], "plasmid", f"{r['contig_id']}|{cluster}",
                               src, label))
    elif rows:
        raise ValueError(f"{os.path.basename(path)} is not a MOB-suite mob_recon contig_report.txt "
                         "or mge.report.txt.")
    return out


# column names accepted in a plain element table (lower case)
_COLUMNS = dict(contig=("contig", "seq", "sequence", "seq_id", "seqid", "seq_name", "chrom", "record",
                        "contig_id", "source_seq"),
                start=("start", "begin", "from"), end=("end", "stop", "to"),
                kind=("kind", "type", "class", "element_type"), label=("label", "name", "id"),
                genome=("genome", "sample", "isolate", "strain", "file", "assembly"))
_KIND_WORDS = {"prophage": "provirus", "provirus": "provirus", "phage": "virus", "virus": "virus",
               "plasmid": "plasmid", "is": "IS", "insertion sequence": "IS", "transposon": "transposon",
               "integron": "integron", "ice": "element", "element": "element"}


def kind_of(text):
    """'Prophage', 'insertion sequence', 'IS' ... -> one of KINDS ('element' when unknown)."""
    t = (text or "").strip()
    return t if t in KINDS else _KIND_WORDS.get(t.lower(), "element")


def kind_in(text, default="element"):
    """The kind named somewhere in a free text, such as a FASTA description ('Tn7 transposon',
    'insertion sequence of Tn10'), or `default` when it names none."""
    t = (text or "").strip()
    if kind_of(t) != "element":                 # the whole text ('insertion sequence')
        return kind_of(t)
    for word in re.split(r"[\s,;|]+", t):       # one of its words ('Tn7 transposon')
        if word and kind_of(word) != "element":
            return kind_of(word)
    return default


def read_plain(path):
    """A table of your own, tab- or comma-separated, with a header naming the columns contig,
    start and end (1-based, inclusive) and optionally kind and label; or a BED file
    (contig, 0-based start, end, optional name), recognised by its .bed extension."""
    with open(path, newline="", encoding="utf-8-sig", errors="replace") as fh:
        lines = [l for l in fh if l.strip() and not l.startswith(("#", "track", "browser"))]
    if not lines:
        return []
    delim = "\t" if "\t" in lines[0] else ","
    rows = list(csv.reader(lines, delimiter=delim))
    src = os.path.basename(path)
    if path.lower().endswith(".bed"):
        return [element(r[0], int(r[1]) + 1, r[2], "element", r[3] if len(r) > 3 else r[0], "table",
                        r[3] if len(r) > 3 else "") for r in rows]
    head = [h.strip().lower() for h in rows[0]]
    col = {k: next((head.index(n) for n in names if n in head), None) for k, names in _COLUMNS.items()}
    missing = [k for k in ("contig", "start", "end") if col[k] is None]
    if missing:
        raise ValueError(f"{src}: no {', '.join(missing)} column. A table needs a header with "
                         "contig, start and end (and optionally kind and label), e.g.\n"
                         "contig\tstart\tend\tkind\tlabel")
    get = lambda r, k: r[col[k]].strip() if col[k] is not None and col[k] < len(r) else ""
    out = []
    for r in rows[1:]:
        el = element(get(r, "contig"), get(r, "start").replace(",", ""), get(r, "end").replace(",", ""),
                     kind_of(get(r, "kind")), get(r, "label") or get(r, "contig"), "table", get(r, "label"))
        if get(r, "genome"):       # several assemblies whose contigs share names (contig_1, contig_2...)
            el["genome"] = get(r, "genome")
        out.append(el)
    return out


def read_table(path):
    """Element coordinates from any supported table, recognised by its header: geNomad, CheckV,
    ISEScan, IntegronFinder, MOB-suite, or a plain table / BED file (see read_plain)."""
    with open(path, encoding="utf-8-sig", errors="replace") as fh:
        line = next((l for l in fh if not l.startswith("#")), "").rstrip("\r\n")
    header = set(line.split("\t")) | set(line.split(","))
    if {"seqID", "family", "isBegin", "isEnd"} <= header:
        return read_isescan(path)
    if {"ID_integron", "ID_replicon", "pos_beg"} <= header:
        return read_integronfinder(path)
    if {"molecule_type", "contig_id"} <= header or {"mge_type", "contig_start"} <= header:
        return read_mob_recon(path)
    if "region_coords_bp" in header:
        return read_checkv(path)
    if {"source_seq", "start", "end"} <= header or "coordinates" in header or "plasmid_score" in header:
        return read_genomad(path)
    return read_plain(path)


# INSDC /mobile_element_type values -> kind
GBK_KINDS = {"insertion sequence": "IS", "transposon": "transposon", "retrotransposon": "transposon",
             "non-LTR retrotransposon": "transposon", "MITE": "transposon", "integron": "integron",
             "superintegron": "integron"}


def read_gbk_elements(path):
    """Elements annotated in a GenBank file: mobile_element features (e.g. the IS elements of NCBI
    records) and misc_feature/prophage features whose note names a prophage."""
    out = []
    for rec in records(path):
        for f in rec.features:
            s, e = int(f.location.start) + 1, int(f.location.end)
            if f.type == "mobile_element":
                kind_text, _, label = f.qualifiers.get("mobile_element_type", ["other"])[0].partition(":")
                kind = GBK_KINDS.get(kind_text.strip(), "element")
            elif f.type in ("misc_feature", "prophage"):
                note = " ".join(f.qualifiers.get("note", []))
                m = re.search(r"prophage\s*(\S*)", note, re.I)
                if f.type == "misc_feature" and not m:
                    continue
                kind, kind_text, label = "provirus", "prophage", (m.group(1) if m else "")
            else:
                continue
            out.append(element(rec.id, s, e, kind, f"{rec.id}|{label or kind_text}", "GenBank",
                               label.strip()))
    return out


def parse_element(text):
    """'start-end', 'start-end:kind' or 'start-end:kind:label' typed by the user for one row."""
    span, _, rest = text.partition(":")
    kind, _, label = rest.partition(":")
    s, e = re.split(r"\s*-\s*", span.replace(",", "").strip())
    return element("", s, e, kind.strip() or "element", source="user", label=label.strip())


def record_ids(path, record=None):
    """Names an element's contig may have on the row's record, as name -> offset of that contig
    in the record: record id, id without version, LOCUS name, the file stem for a file holding a
    single record (all at 0), and the contigs joined into the record (RAST genbank_merged)."""
    rec = get_record(path, record)
    names = dict.fromkeys(ids(rec), 0)
    if len(records(path)) == 1:
        names[os.path.splitext(os.path.basename(path).removesuffix(".gz"))[0]] = 0
    for name, off in parts(rec).items():
        names.setdefault(name, off)
    return names


def rename_by_sequence(elements, fasta_paths, genomes):
    """Annotators may rename contigs (Bakta: contig_1, DFAST: sequence001). Elements named after
    the assembly the detector ran on are renamed to the GenBank record with the same sequence.
    Returns how many elements were renamed."""
    old = {}
    for p in fasta_paths:
        old.update(fasta_names(p))
    new = {}
    for path in dict.fromkeys(g["file"] for g in genomes):
        for rec in records(path):
            if seq_key(rec.seq) in old:
                new[old[seq_key(rec.seq)]] = rec.id
    n = 0
    for el in elements:
        if el["contig"] in new and new[el["contig"]] != el["contig"]:
            el["contig"], n = new[el["contig"]], n + 1
    return n


def split_rows(genomes, elements):
    """A row whose file holds several records (a whole annotated assembly) and no chosen record
    becomes one row per record carrying an element, in file order. Rows with hand-typed
    elements are left alone. Returns the new rows and the rows still holding several records."""
    out, multi = [], []
    for g in genomes:
        recs = records(g["file"])
        if len(recs) == 1 or g.get("record") or g.get("elements"):
            out.append(g)
            if len(recs) > 1 and not g.get("record"):
                multi.append(g)
            continue
        contigs = {el["contig"] for el in elements}
        hit = [r for r in recs if contigs & (ids(r) | set(parts(r)))]
        if not hit:
            out.append(g)
            multi.append(g)
        out += [dict(g, record=r.id, elements=[]) for r in hit]
    return out, multi


def genome_stem(g):
    """A row's file name without its GenBank extensions, e.g. 27P for 27P_assembly.gbff.gz -> 27P_assembly."""
    stem = os.path.basename(g["file"])
    for ext in (".gz", ".gbff", ".gbk", ".gbf", ".gb", ".genbank"):
        stem = stem[:-len(ext)] if stem.lower().endswith(ext) else stem
    return stem


def genome_names(g):
    """Names a row's genome may have in a table's genome column: its file name with and without
    extensions, and the name given to the row; lower case."""
    base = os.path.basename(g["file"])
    out = {base.lower(), (g.get("name") or "").lower()}
    stem = base
    for ext in (".gz", ".gbff", ".gbk", ".gbf", ".gb", ".genbank"):
        stem = stem[:-len(ext)] if stem.lower().endswith(ext) else stem
        out.add(stem.lower())
    return out - {""}


def write_table(path, genomes):
    """Write the elements of the rows as a plain table, the format read_plain reads back, so that a
    figure's elements can be reused, edited by hand or kept as a record of what was drawn.

    Coordinates are those of each row's contig, as they are drawn. Returns how many were written.
    """
    rows = []
    for g in genomes:
        if not g.get("elements"):
            continue
        contig = get_record(g["file"], g.get("record")).id
        for el in g["elements"]:
            rows.append((genome_stem(g), contig, el["start"], el["end"], el["kind"],
                         el.get("label", "")))
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("genome\tcontig\tstart\tend\tkind\tlabel\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    return len(rows)


def attach(genomes, elements):
    """Add each element to the genome whose record it lies on (and, when the element names its
    genome, only to rows of that genome). Returns the elements not placed."""
    names = [record_ids(g["file"], g.get("record")) for g in genomes]
    unplaced = []
    for el in elements:
        hits = [(g, n[el["contig"]]) for g, n in zip(genomes, names) if el["contig"] in n and
                (not el.get("genome") or el["genome"].lower() in genome_names(g))]
        for g, off in hits:
            have = g.setdefault("elements", [])
            new = dict({k: v for k, v in el.items() if k not in ("contig", "genome")},
                       start=el["start"] + off, end=el["end"] + off)
            # the same element read from two tables (e.g. geNomad provirus and virus summary) once
            if not any((e["start"], e["end"], e["kind"]) == (new["start"], new["end"], new["kind"])
                       for e in have):
                have.append(new)
        if not hits:
            unplaced.append(el)
    return unplaced


def to_row(elements, crop_start, crop_end, contig_length, reverse):
    """Elements in row coordinates after cropping to crop_start..crop_end (1-based) and reversing.

    Each gets left_open/right_open: that end is the contig end or was cut by the crop, so the
    element may continue beyond what is drawn."""
    L = crop_end - crop_start + 1
    out = []
    for el in elements:
        s, e = el["start"] - crop_start + 1, el["end"] - crop_start + 1
        if e < 1 or s > L:
            continue
        lo = el["start"] < crop_start or el["start"] == 1
        ro = el["end"] > crop_end or el["end"] == contig_length
        s, e = max(s, 1), min(e, L)
        if reverse:
            s, e, lo, ro = L - e + 1, L - s + 1, ro, lo
        out.append(dict(el, start=s, end=e, left_open=lo, right_open=ro))
    return out
