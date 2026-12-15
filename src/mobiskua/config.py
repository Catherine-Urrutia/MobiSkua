"""Figure options, project files (.mobiskua.json) and the equivalent command line.

Every saved figure gets a <figure>.mobiskua.json next to it with all the options, so it can
be redrawn or reopened in the window.
"""
import json, os, re, shlex

from .palettes import PALETTE_ALIASES

PROJECT_SUFFIX = ".mobiskua.json"

DEFAULTS = dict(genomes=[], output="figure.svg", colour_by="auto", highlight="", highlight_amg=True,
                align="", compare="tblastx", min_identity=30, min_length=60, evalue=1e-5,
                labels="highlighted", palette="slate", width_mm=183, title="",
                between_groups=False, flank_kb=None, host_genes="grey", tree="", ladderize=False,
                tree_width_mm=30)

# tree: a Newick file, or "genes" for a gene-content dendrogram (see tree.py)
TREE_KEYWORDS = ("genes",)

# elements: mobile genetic elements on this genome, 1-based contig coordinates (see elements.py)
# record: which contig of a file holding several (None = the first)
GENOME_DEFAULTS = dict(file="", record=None, name="", species="", group="", reverse=False, start=None,
                       end=None, elements=[])


def new_genome(path, **kw):
    g = dict(GENOME_DEFAULTS, file=path, elements=[])
    g.update(kw)
    return g


def parse_region(text):
    """'53834-84706' -> (53834, 84706); empty -> (None, None)."""
    text = (text or "").replace(",", "").replace(".", "").strip()
    if not text:
        return None, None
    a, b = re.split(r"\s*[-:]\s*", text)
    return int(a), int(b)


def project_path(figure_path):
    return os.path.splitext(figure_path)[0] + PROJECT_SUFFIX


def relative(path, base):
    """path relative to base, or absolute when that is impossible (another drive on Windows).

    Relative paths are written with "/" so a project saved on Windows opens on Linux and macOS."""
    try:
        return os.path.relpath(os.path.abspath(path), base).replace(os.sep, "/")
    except ValueError:
        return os.path.abspath(path)


def save_project(cfg, figure_path):
    """Write the options next to the figure; genome paths are relative so the folder can move."""
    path = project_path(figure_path)
    base = os.path.dirname(os.path.abspath(path))
    rel = [dict(g, file=relative(g["file"], base)) for g in cfg["genomes"]]
    tree = cfg.get("tree") or ""
    if tree and tree not in TREE_KEYWORDS:
        tree = relative(tree, base)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(dict(cfg, genomes=rel, tree=tree, output=os.path.basename(figure_path)), fh, indent=2,
                  ensure_ascii=False)
    return path


def load_project(path):
    cfg = dict(DEFAULTS)
    with open(path, encoding="utf-8") as fh:
        cfg.update(json.load(fh))
    cfg["palette"] = PALETTE_ALIASES.get(cfg["palette"], cfg["palette"])
    base = os.path.dirname(os.path.abspath(path))
    cfg["genomes"] = [{**GENOME_DEFAULTS, **g, "elements": list(g.get("elements") or [])}
                      for g in cfg["genomes"]]
    for g in cfg["genomes"]:
        if not os.path.isabs(g["file"]):
            g["file"] = os.path.normpath(os.path.join(base, g["file"].replace("\\", "/")))
    if cfg["tree"] and cfg["tree"] not in TREE_KEYWORDS and not os.path.isabs(cfg["tree"]):
        cfg["tree"] = os.path.normpath(os.path.join(base, cfg["tree"].replace("\\", "/")))
    if not os.path.isabs(cfg["output"]):
        cfg["output"] = os.path.normpath(os.path.join(base, cfg["output"]))
    return cfg


def to_command(cfg):
    """Command line that redraws the same figure."""
    q = lambda s: shlex.quote(str(s))
    genomes = cfg["genomes"]
    parts = ["mobiskua"] + [q(g["file"]) for g in genomes] + ["-o", q(cfg["output"])]
    rev = [str(i + 1) for i, g in enumerate(genomes) if g.get("reverse")]
    if rev:
        parts += ["--reverse", ",".join(rev)]
    for i, g in enumerate(genomes):
        if g.get("record"):
            parts += ["--record", q(f"{i + 1}:{g['record']}")]
        if g.get("start") or g.get("end"):
            parts += ["--region", f"{i + 1}:{g.get('start') or 1}-{g.get('end') or ''}"]
        if g.get("name"):
            parts += ["--name", q(f"{i + 1}:{g['name']}")]
        if g.get("species"):
            parts += ["--species", q(f"{i + 1}:{g['species']}")]
        for el in g.get("elements") or []:
            label = f":{el['label']}" if el.get("label") else ""
            parts += ["--element", q(f"{i + 1}:{el['start']}-{el['end']}:{el['kind']}{label}")]
    i = 0
    while i < len(genomes):              # groups as row ranges: --group 1-3:"title"
        j, grp = i, genomes[i].get("group") or ""
        while j + 1 < len(genomes) and (genomes[j + 1].get("group") or "") == grp:
            j += 1
        if grp:
            parts += ["--group", q(f"{i + 1}-{j + 1}:{grp}" if j > i else f"{i + 1}:{grp}")]
        i = j + 1
    for k in ("highlight", "align", "colour_by", "compare", "min_identity", "min_length", "labels",
              "palette", "width_mm", "title", "flank_kb", "host_genes", "tree", "tree_width_mm"):
        if cfg[k] != DEFAULTS[k]:
            parts += ["--" + k.replace("_", "-"), q(cfg[k])]
    if not cfg["highlight_amg"]:
        parts.append("--no-amg")
    if cfg["between_groups"]:
        parts.append("--between-groups")
    if cfg.get("ladderize"):
        parts.append("--ladderize")
    return " ".join(parts)
