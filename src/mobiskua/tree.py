"""Panel A: a tree beside the figure, with the rows in the order of its leaves.

The tree is a Newick file (IQ-TREE, RAxML, FastTree, VICTOR...) whose leaves are matched to the
rows by row name, record id (with or without version), LOCUS name or file name; spaces and
underscores are the same, case is ignored. Leaves without a row are pruned; rows without a leaf go
below the tree. Instead of a file, 'genes' builds a gene-content dendrogram: UPGMA on the share
of homologous gene families (see families.py) between rows.
"""
import copy, os, re

from Bio import Phylo

from .genbank import row_name
from .records import get_record

GENE_CONTENT = "genes"


def norm(text):
    return re.sub(r"[\s_]+", "_", str(text or "").strip().strip("'\"")).lower()


def row_keys(g):
    """Names a row may have in a tree, most specific first."""
    rec = get_record(g["file"], g.get("record"))
    stem = os.path.basename(g["file"])
    for ext in (".gz", ".gbk", ".gbff", ".gbf", ".gb", ".genbank"):
        stem = stem[:-len(ext)] if stem.endswith(ext) else stem
    keys = [g.get("name"), row_name(g, rec), rec.id, rec.id.split(".")[0], rec.name, g.get("record"), stem]
    return [norm(k) for k in keys if k]


def read_newick(path):
    trees = list(Phylo.parse(path, "newick"))
    if not trees:
        raise ValueError(f"{os.path.basename(path)} holds no Newick tree.")
    return trees[0]


def match(tree, genomes):
    """leaf -> row index. A row is taken by one leaf only, preferring a match on its name."""
    keys = [row_keys(g) for g in genomes]
    out, taken = {}, set()
    for leaf in tree.get_terminals():
        n = norm(leaf.name)
        cands = [(k.index(n), i) for i, k in enumerate(keys) if n in k and i not in taken]
        if cands:
            i = min(cands)[1]
            out[leaf] = i
            taken.add(i)
    return out


def gene_content_tree(cfg, log):
    """UPGMA tree on 1 - Jaccard similarity of the gene families of each row."""
    from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
    from .export import genes
    from .families import DEFAULT_COVERAGE, DEFAULT_IDENTITY, families
    n = len(cfg["genomes"])
    gl = genes(dict(cfg, tree=""), "all")
    families(gl, cfg.get("family_identity", DEFAULT_IDENTITY), cfg.get("family_coverage", DEFAULT_COVERAGE),
             log)
    sets = [set() for _ in range(n)]
    for g in gl:
        sets[g["row"] - 1].add(g["family"])
    names = [f"row{i}" for i in range(n)]
    dist = lambda a, b: 1 - len(a & b) / len(a | b) if a | b else 1.0
    dm = DistanceMatrix(names, [[dist(sets[i], sets[j]) for j in range(i)] + [0] for i in range(n)])
    tree = DistanceTreeConstructor().upgma(dm)
    return tree, {leaf: int(leaf.name[3:]) for leaf in tree.get_terminals()}


def layout(cfg, log=print):
    """Row order and the tree to draw: (order, info). order lists cfg['genomes'] indices top to
    bottom; info is None when there is no tree to draw."""
    genomes = cfg["genomes"]
    plain = list(range(len(genomes)))
    source = (cfg.get("tree") or "").strip()
    if not source or len(genomes) < 2:
        return plain, None
    if source == GENE_CONTENT:
        try:
            tree, leaf_row = gene_content_tree(cfg, log)
        except RuntimeError as e:
            log(f"Warning: no gene-content tree. {e}")
            return plain, None
    else:
        tree = copy.deepcopy(read_newick(source))
        leaf_row = match(tree, genomes)
        extra = [leaf for leaf in tree.get_terminals() if leaf not in leaf_row]
        if len(leaf_row) < 2:
            log(f"Warning: the tree matches {len(leaf_row)} row(s), so it is not drawn. Its leaves are "
                f"e.g. {', '.join(l.name or '?' for l in tree.get_terminals()[:4])}; name the rows like "
                f"them (Rename...) or rename the leaves.")
            return plain, None
        for leaf in extra:
            tree.prune(leaf)
        if extra:
            log(f"Note: {len(extra)} tree leaves have no row and were left out, e.g. {extra[0].name}.")
    if cfg.get("ladderize"):
        tree.ladderize()
    leaves = tree.get_terminals()
    order = [leaf_row[l] for l in leaves]
    missing = [i for i in plain if i not in order]
    if missing:
        log(f"Note: {len(missing)} row(s) are not in the tree and go below it.")
    lengths = source != GENE_CONTENT and any(c.branch_length for c in tree.find_clades() if c is not tree.root)
    return order + missing, dict(tree=tree, pos={l: k for k, l in enumerate(leaves)}, lengths=lengths or
                                 source == GENE_CONTENT, gene_content=source == GENE_CONTENT)


def nice_length(span):
    for m in (1, 2, 5):
        for e in range(-5, 3):
            v = m * 10 ** e
            if v >= span / 5:
                return v
    return span


def draw_tree(tax, info, Y, ybot, ytop, ink, ink2):
    """Rectangular tree in its own axes, leaves at the y of their rows."""
    tree = info["tree"]
    tree.root.branch_length = 0
    if info["lengths"]:
        x = tree.depths()
    else:                       # cladogram: leaves aligned, nodes placed by their height
        height = {}
        for c in tree.find_clades(order="postorder"):
            height[c] = 0 if c.is_terminal() else 1 + max(height[k] for k in c.clades)
        x = {c: height[tree.root] - h for c, h in height.items()}
    xmax = max(x.values()) or 1.0
    y = {}
    for c in tree.find_clades(order="postorder"):
        y[c] = Y[info["pos"][c]] if c.is_terminal() else (min(y[k] for k in c.clades) +
                                                           max(y[k] for k in c.clades)) / 2
    kw = dict(color=ink, lw=0.6, solid_capstyle="butt", zorder=2)
    for c in tree.find_clades():
        if c.is_terminal():
            if x[c] < xmax:
                tax.plot([x[c], xmax], [y[c], y[c]], color="#bbbbbb", lw=0.4, ls=(0, (1, 1.5)), zorder=1)
            continue
        tax.plot([x[c], x[c]], [min(y[k] for k in c.clades), max(y[k] for k in c.clades)], **kw)
        for k in c.clades:
            tax.plot([x[c], x[k]], [y[k], y[k]], **kw)
        support = None if info["gene_content"] or c is tree.root else (
            c.confidence if c.confidence is not None else c.name)
        if support is not None:
            text = f"{support:g}" if isinstance(support, (int, float)) else str(support)
            tax.annotate(text, xy=(x[c], y[c]), xytext=(-1.5, 1), textcoords="offset points", ha="right",
                         va="bottom", fontsize=4.5, color=ink2)
    tax.set_xlim(-0.04 * xmax, xmax)
    tax.set_ylim(ybot, ytop)
    tax.axis("off")
    if info["lengths"]:
        bar = nice_length(xmax)
        yb = ybot + 0.15
        tax.plot([0, bar], [yb, yb], color=ink, lw=0.7, solid_capstyle="butt")
        caption = f"{bar:g}" + (" (gene-content distance)" if info["gene_content"] else "")
        tax.text(0, yb - 0.04, caption, ha="left", va="top", fontsize=5, color=ink2)
