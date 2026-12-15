"""GenBank files from any annotator (Prokka, Bakta, PGAP, DFAST, RAST, Pharokka...): plain or
gzipped, with one record or many (one per contig). Each file is parsed once and kept in memory."""
import gzip, hashlib, io, os, re, warnings
from functools import lru_cache
from Bio import BiopythonParserWarning, SeqIO


def _open(path):
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    # annotators write ASCII or UTF-8; an odd byte must not stop the reading on Windows (cp1252)
    kw = dict(encoding="utf-8", errors="replace")
    return gzip.open(path, "rt", **kw) if gz else open(path, **kw)


def repair_locus(text):
    """Prokka glues long contig names to the length and wraps the date to the next line:
        LOCUS       NODE_3_length_188106_cov_23.418188106 bp   DNA linear
        26-OCT-2026
    Such LOCUS lines are rebuilt, the length being counted from the sequence under ORIGIN."""
    out = []
    for chunk in re.split(r"(?m)^(?=LOCUS)", text):
        head, _, rest = chunk.partition("\n")
        if not head.startswith("LOCUS") or re.match(r"LOCUS\s+\S+\s+\d+ bp", head):
            out.append(chunk)
            continue
        date, _, after = rest.partition("\n")
        if re.fullmatch(r"\s*\d{2}-[A-Z]{3}-\d{4}\s*", date):
            head, rest = f"{head} {date.strip()}", after
        seq = rest.partition("\nORIGIN")[2].partition("\n//")[0]
        n = str(sum(c.isalpha() for c in seq.partition("\n")[2]))
        token, _, tail = head[5:].strip().partition(" bp")
        name = token[:-len(n)] if token.endswith(n) and len(token) > len(n) else token
        out.append(f"LOCUS       {name} {n} bp{tail}\n{rest}")
    return "".join(out)


@lru_cache(maxsize=8)
def _read(path, mtime):
    with _open(path) as fh:
        text = fh.read()
    # long contig names in LOCUS lines (Bakta, Prokka) are normal, not worth a warning
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", BiopythonParserWarning)
        try:
            recs = tuple(SeqIO.parse(io.StringIO(text), "genbank"))
        except ValueError as e:
            if "LOCUS" not in str(e):
                raise
            recs = tuple(SeqIO.parse(io.StringIO(repair_locus(text)), "genbank"))
    if not recs:
        raise ValueError(f"{os.path.basename(path)} has no GenBank records.")
    return recs


def records(path):
    """All records of a GenBank file. Do not modify them: they are shared."""
    path = os.path.abspath(path)
    return _read(path, os.path.getmtime(path))


def ids(rec):
    """Names a record may be referred to by: id, id without version and LOCUS name."""
    return {rec.id, rec.id.split(".")[0], rec.name}


def parts(rec):
    """Contigs joined into one record (RAST genbank_merged: fasta_record features), as
    name -> 0-based offset; a plain record gives {}."""
    out = {}
    for f in rec.features:
        if f.type == "fasta_record":
            for name in f.qualifiers.get("label", []) + f.qualifiers.get("note", []):
                out.setdefault(name, int(f.location.start))
    return out


def get_record(path, record=None):
    """The record with this id or name, or the first one."""
    recs = records(path)
    if not record:
        return recs[0]
    for r in recs:
        if record in ids(r):
            return r
    raise ValueError(f"No record '{record}' in {os.path.basename(path)}; it has {len(recs)}, "
                     f"e.g. {', '.join(r.id for r in recs[:5])}.")


def seq_key(seq):
    return hashlib.md5(str(seq).upper().encode()).hexdigest()


def fasta_records(path):
    """Records of a FASTA file (plain or gzipped)."""
    with _open(path) as fh:
        return list(SeqIO.parse(fh, "fasta"))


def fasta_names(path):
    """Sequence key -> header id of a FASTA file (plain or gzipped)."""
    return {seq_key(r.seq): r.id for r in fasta_records(path)}
