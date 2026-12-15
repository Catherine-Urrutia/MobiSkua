"""Finding a known element in the rows: a reference sequence (a transposon, an insertion sequence,
a plasmid) is blasted against the contigs with blastn and each hit becomes an element.

This is how an element table is built inside MobiSkua, without a script, when no detector covers
what you are looking for. For a survey of a genome use a detector instead (ISEScan for insertion
sequences, IntegronFinder for integrons, geNomad for proviruses and plasmids): this searches only
for the sequences you give it.
"""
import os, tempfile

from .elements import element, kind_in
from .homology import run_blast
from .records import fasta_records, records

try:
    from Bio.Seq import UndefinedSequenceError
except ImportError:                                  # older Biopython
    UndefinedSequenceError = ValueError

IDENTITY = 80.0          # default minimum identity of a hit (%)
MIN_LENGTH = 500         # default minimum length of a hit (bp)
EVALUE = 1e-20
WHOLE = 95.0             # a hit covering this much of the reference counts as the whole element


def references(fasta_paths, kind=None):
    """Reference sequences to look for, as a blast query id -> (label, kind, length).

    The label is the FASTA id; the kind is the one its description names ('>Tn7 transposon',
    '>IS10R insertion sequence'), 'element' when it names none, or `kind` for all of them. Query
    ids are made up, so references from different files may share a name.
    """
    out = {}
    for path in fasta_paths:
        for rec in fasta_records(path):
            desc = rec.description[len(rec.id):] if rec.description.startswith(rec.id) else rec.description
            out[f"q{len(out) + 1}"] = (rec.id, kind or kind_in(desc), len(rec.seq), str(rec.seq))
    if not out:
        raise ValueError(f"No sequences in {', '.join(os.path.basename(p) for p in fasta_paths)}.")
    return out


def _subject(path, directory):
    """Write the records of a GenBank file as a FASTA to blast against; how many were written."""
    n = 0
    with open(os.path.join(directory, "s.fa"), "w", encoding="ascii", errors="replace") as fh:
        for rec in records(path):
            try:
                seq = str(rec.seq)
            except UndefinedSequenceError:
                continue                             # annotation without the sequence
            if seq:
                fh.write(f">{rec.id}\n{seq}\n")
                n += 1
    return n


def _drop_nested(hits):
    """Drop a hit whose span lies inside a longer hit of the same reference on the same contig
    (blastn reports a repeat several times over)."""
    hits = sorted(hits, key=lambda h: -(h[3] - h[2]))
    kept = []
    for h in hits:
        if not any(k[:2] == h[:2] and k[2] <= h[2] and h[3] <= k[3] for k in kept):
            kept.append(h)
    return kept


def find(fasta_paths, gbk_paths, identity=IDENTITY, min_length=MIN_LENGTH, kind=None, evalue=EVALUE):
    """Elements found by blasting the reference sequences of `fasta_paths` against the records of
    each GenBank file of `gbk_paths`.

    Hits below `identity` (%) or `min_length` (bp) are dropped, and so are hits nested in a longer
    hit of the same reference on the same contig. A hit covering less than WHOLE % of its reference
    is labelled with the part that was found, e.g. 'Tn7 (8219-14067)', which is how an element
    interrupted by another one reads. Each element names the file it was found in, so rows of
    different assemblies whose contigs share names (contig_1, contig_2...) do not mix.
    """
    refs = references(fasta_paths, kind)
    out = []
    for gbk in dict.fromkeys(gbk_paths):
        with tempfile.TemporaryDirectory() as tmp:
            if not _subject(gbk, tmp):
                continue                             # no sequence in this file: nothing to search
            with open(os.path.join(tmp, "q.fa"), "w", encoding="ascii", errors="replace") as fh:
                for qid, (_, _, _, seq) in refs.items():
                    fh.write(f">{qid}\n{seq}\n")
            run_blast(["blastn", "-query", "q.fa", "-subject", "s.fa", "-evalue", str(evalue),
                       "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send",
                       "-out", "hits.tsv"], tmp)
            with open(os.path.join(tmp, "hits.tsv"), encoding="utf-8") as fh:
                rows = [l.split("\t") for l in fh.read().splitlines() if l]
        hits = []
        for qid, contig, pident, length, qs, qe, ss, se in rows:
            if int(length) < min_length or float(pident) < identity or qid not in refs:
                continue
            lo, hi = sorted((int(ss), int(se)))
            qlo, qhi = sorted((int(qs), int(qe)))
            hits.append((qid, contig, lo, hi, qlo, qhi))
        for qid, contig, lo, hi, qlo, qhi in _drop_nested(hits):
            label, el_kind, qlen, _ = refs[qid]
            if (qhi - qlo + 1) * 100.0 / qlen < WHOLE:
                label = f"{label} ({qlo}-{qhi})"
            el = element(contig, lo, hi, el_kind, f"{contig}|{label}_{lo}", "blastn", label)
            el["genome"] = os.path.basename(gbk)
            out.append(el)
    return out
