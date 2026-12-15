"""Homology between neighbouring rows (tblastx or blastn), cached on disk."""
import hashlib, os, shutil, subprocess, sys, tempfile
from collections import namedtuple


def cache_dir():
    """~/.cache/mobiskua (Linux, macOS) or %LOCALAPPDATA%\\mobiskua\\cache (Windows)."""
    if os.name == "nt":
        return os.path.join(os.environ.get("LOCALAPPDATA") or os.path.expanduser("~"), "mobiskua", "cache")
    return os.path.join(os.environ.get("XDG_CACHE_HOME") or os.path.expanduser("~/.cache"), "mobiskua")


CACHE = cache_dir()

# coordinates are 0-based half-open on each sequence; inverted = hit on opposite strands;
# length = alignment length (aa for tblastx, bp for blastn)
Hit = namedtuple("Hit", "q_start q_end s_start s_end identity inverted length evalue bitscore",
                 defaults=(0, 0.0, 0.0))

BLAST_HELP = ("Install BLAST+ (https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html; "
              "Ubuntu: sudo apt install ncbi-blast+; conda: conda install -c bioconda blast) "
              "or set MOBISKUA_BLAST to the folder holding its programs.")


def blast_exe(name):
    """Path of a BLAST+ program: in $MOBISKUA_BLAST, in the blast folder shipped next to the
    Windows app, or on the PATH. None when not found."""
    dirs = [os.environ.get("MOBISKUA_BLAST", "")]
    if getattr(sys, "frozen", False):                 # the packaged Windows app
        dirs.append(os.path.join(os.path.dirname(sys.executable), "blast"))
    for d in dirs:
        if d and shutil.which(name, path=d):
            return shutil.which(name, path=d)
    return shutil.which(name)


def run_blast(args, cwd):
    """Run a BLAST+ program inside cwd with file names relative to it (BLAST cannot handle spaces in
    some paths, common on Windows), without opening a console window."""
    exe = blast_exe(args[0])
    if not exe:
        raise RuntimeError(f"{args[0]} was not found. {BLAST_HELP}")
    kw = dict(creationflags=subprocess.CREATE_NO_WINDOW) if os.name == "nt" else {}
    r = subprocess.run([exe] + list(args[1:]), cwd=cwd, stdin=subprocess.DEVNULL,
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, **kw)
    if r.returncode:
        raise RuntimeError(f"{args[0]} failed: {r.stderr.decode(errors='replace').strip()[-600:]}")


def compare(a, b, cfg):
    """Hits between rows a and b that pass the identity/length/E-value filters, lowest identity first.
    Empty when the comparison is off or BLAST+ is missing (see blast_exe)."""
    prog = cfg["compare"]
    if prog not in ("tblastx", "blastn") or not blast_exe(prog):
        return []
    os.makedirs(CACHE, exist_ok=True)
    key = hashlib.md5(f"{prog}|{cfg['evalue']}|{a['seq']}|{b['seq']}".encode()).hexdigest()[:20]
    out = os.path.join(CACHE, key + ".tsv")
    if not os.path.exists(out):
        with tempfile.TemporaryDirectory() as tmp:
            for name, row in (("a.fa", a), ("b.fa", b)):
                with open(os.path.join(tmp, name), "w", encoding="ascii", errors="replace") as fh:
                    fh.write(f">{name[0]}\n{row['seq']}\n")
            cmd = [prog, "-query", "a.fa", "-subject", "b.fa", "-outfmt", "6",
                   "-evalue", str(cfg["evalue"]), "-out", "hits.tsv"]
            if prog == "tblastx":
                cmd += ["-query_gencode", "11", "-db_gencode", "11"]
            run_blast(cmd, tmp)
            shutil.move(os.path.join(tmp, "hits.tsv"), out + ".tmp")
        os.replace(out + ".tmp", out)
    with open(out, encoding="utf-8") as fh:
        return filter_hits(fh, cfg)


def filter_hits(lines, cfg):
    """Parse BLAST outfmt 6 lines and drop weak hits and hits nested in a longer one."""
    hits = []
    for line in lines:
        x = line.split("\t")
        pid, length, ev = float(x[2]), int(x[3]), float(x[10])
        if length < cfg["min_length"] or pid < cfg["min_identity"] or ev > cfg["evalue"]:
            continue
        q1, q2, s1, s2 = (int(v) for v in x[6:10])
        hits.append(Hit(min(q1, q2) - 1, max(q1, q2), min(s1, s2) - 1, max(s1, s2), pid,
                        (q2 > q1) != (s2 > s1), length, ev, float(x[11])))
    hits.sort(key=lambda h: -(h.q_end - h.q_start))
    kept = []
    for h in hits:   # tblastx reports every frame: drop hits contained in a longer one
        if not any(k.q_start <= h.q_start and h.q_end <= k.q_end and
                   k.s_start <= h.s_start and h.s_end <= k.s_end for k in kept):
            kept.append(h)
    return sorted(kept, key=lambda h: h.identity)    # highest identity drawn on top
