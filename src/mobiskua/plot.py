"""The figure: rows of gene arrows, homology bands, highlighted genes and legend."""
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch, Rectangle
from matplotlib.legend_handler import HandlerPatch
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.transforms import blended_transform_factory

from .config import save_project
from .genbank import load_genome, matches, split_keys, subtitle
from .homology import BLAST_HELP, blast_exe, compare
from .tree import draw_tree, layout
from .palettes import (CATEGORIES, LABELS, EXTRA, GREY, EDGE, INK, INK2, ELEMENT_COLOURS,
                       ELEMENT_LABELS, HOST_FILL, HOST_EDGE, palette)

from matplotlib import font_manager

# Helvetica-like typefaces: Nimbus Sans (Linux), Helvetica (macOS), Arial (Windows)
SANS = ["Nimbus Sans", "Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"]
FONT = next((f for f in SANS if f in {x.name for x in font_manager.fontManager.ttflist}), "DejaVu Sans")

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": [FONT] + [f for f in SANS if f != FONT],
    "font.size": 7, "svg.fonttype": "none", "pdf.fonttype": 42,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.04,
    # species italics in the same typeface as the rest
    "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": f"{FONT}:style=italic",
    "mathtext.bf": f"{FONT}:weight=bold", "mathtext.cal": FONT, "mathtext.sf": FONT,
})

MM = 1 / 25.4
DEFAULT_TREE_MM = 30


class ArrowHandler(HandlerPatch):
    """Legend keys drawn as gene arrows."""
    def create_artists(self, legend, orig, xd, yd, w, h, fontsize, trans):
        x0, y0 = -xd, -yd
        p = Polygon([(x0, y0), (x0 + w * 0.68, y0), (x0 + w, y0 + h / 2), (x0 + w * 0.68, y0 + h),
                     (x0, y0 + h)], fc=orig.get_facecolor(), ec=EDGE, lw=0.4, transform=trans)
        return [p]


def nice_number(span):
    for v in [0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500]:
        if v >= span / 7:
            return v
    return 1000


def in_element(gene, elements):
    """True when the gene's midpoint lies inside one of the row's elements."""
    mid = (gene["start"] + gene["end"]) / 2
    return any(el["start"] - 1 <= mid <= el["end"] for el in elements)


def draw_elements(ax, row, y, off, H):
    """Shade each element and mark its ends: solid = boundary, dotted = contig end or cropped.

    An element inside another (e.g. an IS in a prophage) is drawn over it with shorter, thinner ends.
    Abutting elements of one kind (an IS interrupted by another) share a label, e.g. IS911A/IS30A;
    labels that would overlap drop to a lower line."""
    renderer = ax.figure.canvas.get_renderer()
    groups = []                    # [x0, last element, label text] per label
    for el in sorted(row["elements"], key=lambda e: (e["start"], -e["end"])):
        nested = any(o is not el and o["start"] <= el["start"] and el["end"] <= o["end"] and
                     o["end"] - o["start"] > el["end"] - el["start"] for o in row["elements"])
        x0, x1 = (el["start"] - 1 + off) / 1000, (el["end"] + off) / 1000
        ax.add_patch(Rectangle((x0, y - H / 2 - 0.1), x1 - x0, H + 0.2,
                               fc=ELEMENT_COLOURS[el["kind"]], ec="none", zorder=0.85 if nested else 0.8))
        whole = el["left_open"] and el["right_open"] and el["start"] == 1 and el["end"] == row["length"]
        if whole and not el.get("label"):   # the whole sequence, unnamed: nothing to delimit or label
            continue
        tick, lw = (0.1, 0.5) if nested else (0.14, 0.8)
        for x, open_ in ((x0, el["left_open"]), (x1, el["right_open"])) if not whole else ():
            ax.plot([x, x], [y - H / 2 - tick, y + H / 2 + tick], color=INK2, lw=lw if not open_ else 0.6,
                    ls="-" if not open_ else (0, (1, 1.2)), zorder=4, solid_capstyle="butt")
        label = el.get("label") or el["kind"]
        prev = groups[-1][1] if groups else None
        if prev and prev["kind"] == el["kind"] and 0 <= el["start"] - prev["end"] <= 10:
            groups[-1][1:] = [el, groups[-1][2] + "/" + label]
        else:
            groups.append([x0, el, label])
    lines = []                     # right edge (pixels) of the last label on each line
    for x0, _, label in groups:
        t = ax.text(x0, y - H / 2 - 0.16, label, ha="left", va="top", fontsize=5, style="italic",
                    color=INK2, zorder=4)
        ext = t.get_window_extent(renderer)
        line = next((k for k, right in enumerate(lines) if right + 2 < ext.x0), len(lines))
        if line == len(lines):
            lines.append(0)
        lines[line] = ext.x1
        if line:
            px_per_unit = ax.transData.transform((0, 1))[1] - ax.transData.transform((0, 0))[1]
            t.set_y(y - H / 2 - 0.16 - line * (ext.height + 1) / px_per_unit)


def draw(cfg, log=print):
    if not cfg["genomes"]:
        raise ValueError("No genomes loaded.")
    pal = palette(cfg["palette"])
    row_order, tinfo = layout(cfg, log)        # rows follow the tree's leaves when there is one
    rows = [load_genome(cfg["genomes"][i], cfg.get("flank_kb")) for i in row_order]
    n = len(rows)
    kinds = [k for k in ELEMENT_COLOURS if any(el["kind"] == k for r in rows for el in r["elements"])]
    grey_host = bool(kinds) and cfg.get("host_genes", "grey") == "grey"

    keys = split_keys(cfg["highlight"])
    # highlight keys that match some gene, and AMGs if any: only these go into the legend
    every = [g for r in rows for g in r["genes"]]
    hl_found = [k for k in keys if any(matches(g, [k]) for g in every)]
    hl_amg = cfg["highlight_amg"] and any(g["amg"] for g in every)
    mode = cfg["colour_by"]
    if mode == "auto":
        mode = ("phrog" if any(g["category"] for g in every) else
                "colour" if any(g["colour"] for g in every) else
                "product" if any(g["product"] for g in every) else "grey")
    cat_col = dict(zip([c.lower() for c in CATEGORIES], pal["cols"]))
    used = []

    def colour(g):
        if mode in ("phrog", "product"):
            c = ((g["category"] if mode == "phrog" else g["product_category"]) or "unknown function").lower()
            if c not in cat_col:
                cat_col[c] = EXTRA[(len(cat_col) - len(CATEGORIES)) % len(EXTRA)]
            if c not in used:
                used.append(c)
            return cat_col[c]
        if mode == "colour" and g["colour"]:
            return g["colour"]
        return GREY

    # homology between neighbours (by default only within each group)
    links = []
    if cfg["compare"] in ("tblastx", "blastn") and n > 1 and not blast_exe(cfg["compare"]):
        log(f"Warning: {cfg['compare']} was not found, so the figure has no homology bands. {BLAST_HELP}")
    for i in range(n - 1):
        if rows[i]["group"] != rows[i + 1]["group"] and not cfg["between_groups"]:
            links.append([])
            continue
        if cfg["compare"] in ("tblastx", "blastn"):
            log(f"{cfg['compare']}: {rows[i]['name']} vs {rows[i + 1]['name']} ...")
        links.append(compare(rows[i], rows[i + 1], cfg))

    # offsets: the anchor gene sits at x = 0; rows without it are placed by homology
    off = [0.0] * n
    if cfg["align"].strip():
        anchor = cfg["align"].strip()
        pos = [None] * n
        for i, r in enumerate(rows):
            g = next((g for g in r["genes"] if matches(g, [anchor])), None)
            if g:
                pos[i] = -(g["start"] + g["end"]) / 2
        for _ in range(n):           # propagate to rows without the gene from a placed neighbour
            for i in range(n):
                if pos[i] is not None:
                    continue
                if i > 0 and pos[i - 1] is not None and links[i - 1]:
                    h = max(links[i - 1], key=lambda t: t.q_end - t.q_start)
                    pos[i] = pos[i - 1] + (h.q_start + h.q_end) / 2 - (h.s_start + h.s_end) / 2
                elif i < n - 1 and pos[i + 1] is not None and links[i]:
                    h = max(links[i], key=lambda t: t.q_end - t.q_start)
                    pos[i] = pos[i + 1] + (h.s_start + h.s_end) / 2 - (h.q_start + h.q_end) / 2
        if all(p is None for p in pos):
            log(f"Warning: no genome has '{anchor}'; rows are left-aligned.")
        placed = any(p is not None for p in pos)
        off = [p if p is not None else -r["length"] / 2 if placed else 0.0 for p, r in zip(pos, rows)]

    xmin = min(off) / 1000
    xmax = max(o + r["length"] for o, r in zip(off, rows)) / 1000
    span = xmax - xmin

    # vertical position: 1 unit = 1 row; extra space and a title where each group starts
    Y, heads, y = [], [], 0.0
    for i, r in enumerate(rows):
        new = i == 0 or r["group"] != rows[i - 1]["group"]
        if new and i > 0:
            y -= 0.25
        if new and r["group"]:
            y -= 0.45 if i > 0 else 0
            heads.append((r["group"], y + 0.62))
        Y.append(y)
        y -= 1
    ytop = 0.6 + (0.4 if heads and heads[0][1] > 0 else 0) + (0.3 if tinfo else 0)   # room for A, B
    if cfg["labels"] == "all":           # slanted labels of the first row rise above it
        ytop += 0.45
    ybot = Y[-1] - 0.65

    # size: 10 mm per row + legend; the left margin grows with the longest name
    ROW_MM, H = 10.0, 0.32
    cat_key = "category" if mode == "phrog" else "product_category"
    n_cat = len({(g[cat_key] or "unknown function").lower() for r in rows for g in r["genes"]}) \
        if mode in ("phrog", "product") else 0
    has_links = any(links)
    n_leg = n_cat + bool(hl_found or hl_amg) + len(kinds) + grey_host
    ncol = 3 if has_links else 4
    leg_mm = 6 + 3.6 * -(-n_leg // ncol)
    title_mm = 6 if cfg["title"] else 0
    genes_mm = (ytop - ybot) * ROW_MM
    height = genes_mm + leg_mm + title_mm
    subs = [subtitle(r) for r in rows]
    name_pt = max(max(len(r["name"]) * 6.3, len(s[1]) * 5.3) * 0.53 for r, s in zip(rows, subs)) + 12
    # panel A (tree) on the left, then the row names, then the rows
    tree_frac = min(cfg.get("tree_width_mm") or DEFAULT_TREE_MM, cfg["width_mm"] / 2) / cfg["width_mm"] \
        if tinfo else 0.0
    left = tree_frac + min(0.45, name_pt / 72 / (cfg["width_mm"] * MM) + 0.01)
    fig = plt.figure(figsize=(cfg["width_mm"] * MM, height * MM))
    ax = fig.add_axes([left, leg_mm / height, 0.99 - left, genes_mm / height])
    ax.set_xlim(xmin - 0.01 * span, xmax + 0.01 * span)
    ax.set_ylim(ybot, ytop)
    ax.axis("off")
    if cfg["title"]:
        fig.text(0.01, 1 - 2 / height, cfg["title"], fontsize=8.5, fontweight="bold", va="top")
    edge = blended_transform_factory(fig.transFigure, ax.transData)
    for text, yy in heads:
        ax.text(tree_frac + 0.01, yy, text, transform=edge, ha="left", va="bottom", fontsize=6.4,
                fontweight="bold", color=INK)
        ax.plot([tree_frac + 0.01, 0.99], [yy - 0.04, yy - 0.04], transform=edge, color="#c4c4c4", lw=0.4,
                zorder=0, clip_on=False)

    cmap = LinearSegmentedColormap.from_list("identity", pal["link"])
    norm = Normalize(cfg["min_identity"], 100)
    for i, hits in enumerate(links):
        y1, y2 = Y[i] - H / 2 - 0.03, Y[i + 1] + H / 2 + 0.03
        for h in hits:
            xa = [(h.q_start + off[i]) / 1000, (h.q_end + off[i]) / 1000]
            xb = [(h.s_start + off[i + 1]) / 1000, (h.s_end + off[i + 1]) / 1000]
            if h.inverted:
                xb = xb[::-1]
            ax.add_patch(Polygon([(xa[0], y1), (xa[1], y1), (xb[1], y2), (xb[0], y2)],
                                 fc=cmap(norm(h.identity)), ec="none", zorder=1))

    if cfg["align"].strip():
        ax.plot([0, 0], [Y[-1] - 0.35, 0.45], color=pal["highlight"], lw=0.5, ls=(0, (2, 2)),
                alpha=0.5, zorder=0)

    tip = span * 0.011
    kb_per_pt = span / (cfg["width_mm"] * MM * (0.99 - left) * 72)
    for i, r in enumerate(rows):
        y, o = Y[i], off[i]
        tags = []
        ax.plot([o / 1000, (o + r["length"]) / 1000], [y, y], color=EDGE, lw=0.55, zorder=2,
                solid_capstyle="butt")
        draw_elements(ax, r, y, o, H)
        for g in r["genes"]:
            x0, x1 = (g["start"] + o) / 1000, (g["end"] + o) / 1000
            hd = min(tip, (x1 - x0) * 0.5)
            k = matches(g, keys) if keys else None
            hl = k or (cfg["highlight_amg"] and g["amg"])
            if g["strand"] >= 0:
                pts = [(x0, y - H/2), (x1 - hd, y - H/2), (x1, y), (x1 - hd, y + H/2), (x0, y + H/2)]
            else:
                pts = [(x1, y - H/2), (x0 + hd, y - H/2), (x0, y), (x0 + hd, y + H/2), (x1, y + H/2)]
            host = grey_host and r["elements"] and not hl and not in_element(g, r["elements"])
            fc = pal["highlight"] if hl else HOST_FILL if host else colour(g)
            ax.add_patch(Polygon(pts, closed=True, fc=fc, ec=HOST_EDGE if host else EDGE,
                                 lw=0.4, zorder=3, joinstyle="miter"))
            txt = None
            if hl and cfg["labels"] in ("highlighted", "all"):
                txt = (g["amg"] or g["gene"] or k or g["locus"]).replace("*", "†")
            elif cfg["labels"] == "all" and (g["gene"] or g["product"] and
                                             "hypothetical" not in g["product"].lower()):
                txt = g["gene"] or (g["product"][:22] + "…" if len(g["product"]) > 23 else g["product"])
            if txt:
                rot = 30 if cfg["labels"] == "all" else 0
                t = ax.text((x0 + x1) / 2, y + H / 2 + 0.05, txt, ha="left" if rot else "center",
                            va="bottom", fontsize=6 if hl else 5, rotation=rot,
                            fontweight="bold" if hl else "normal",
                            style="italic" if hl else "normal",
                            color=pal["highlight"] if hl else INK, zorder=6)
                if hl:
                    t.set_bbox(dict(fc="white", ec="none", pad=0.5, alpha=0.9))
                    tags.append((t, (x0 + x1) / 2))
        # two clashing highlighted labels: the left one moves left and the other right
        tags.sort(key=lambda r_: r_[1])
        renderer = fig.canvas.get_renderer()
        # neighbouring genes with the same label (e.g. two integrases) share one, centred over both
        merged = []
        for t, x in tags:
            if merged and merged[-1][0].get_text() == t.get_text() and \
                    merged[-1][0].get_window_extent(renderer).x1 + 2 > t.get_window_extent(renderer).x0:
                first, xs = merged[-1]
                xs.append(x)
                first.set_x(sum(xs) / len(xs))
                t.set_visible(False)
            else:
                merged.append((t, [x]))
        tags = [(t, sum(xs) / len(xs)) for t, xs in merged]
        for (ta, xa), (tb, xb) in zip(tags, tags[1:]):
            if ta.get_window_extent(renderer).x1 + 2 > tb.get_window_extent(renderer).x0:
                mid = (xa + xb) / 2
                ta.set_ha("right"); ta.set_x(mid - 3 * kb_per_pt)
                tb.set_ha("left"); tb.set_x(mid + 3 * kb_per_pt)
        # keep labels inside the drawing area, clear of the row names on the left
        box, (x_lo, x_hi) = ax.get_window_extent(renderer), ax.get_xlim()
        for t, _ in tags:
            ext = t.get_window_extent(renderer)
            if ext.x0 < box.x0:
                t.set_ha("left"); t.set_x(x_lo)
            elif ext.x1 > box.x1:
                t.set_ha("right"); t.set_x(x_hi)
        # a label still overlapping its left neighbour starts just after it
        to_data = ax.transData.inverted()
        for (ta, _), (tb, _) in zip(tags, tags[1:]):
            right = ta.get_window_extent(renderer).x1
            if right + 2 > tb.get_window_extent(renderer).x0:
                tb.set_ha("left"); tb.set_x(to_data.transform((right + 4, 0))[0])
        ax.annotate(r["name"], xy=(xmin - 0.01 * span, y), xytext=(-6, 1.5),
                    textcoords="offset points", ha="right", va="bottom", fontsize=6.3, color=INK,
                    annotation_clip=False)
        ax.annotate(subs[i][0], xy=(xmin - 0.01 * span, y), xytext=(-6, -1.5), textcoords="offset points",
                    ha="right", va="top", fontsize=5.3, color=INK2, annotation_clip=False)

    bar = nice_number(span)
    sx, sy = xmax - bar, Y[-1] - 0.5
    ax.plot([sx, xmax], [sy, sy], color=INK, lw=0.7, solid_capstyle="butt")
    ax.text(sx + bar / 2, sy - 0.04, f"{bar:g} kb" if bar >= 1 else f"{bar * 1000:g} bp",
            ha="center", va="top", fontsize=6)

    # legend
    lg = fig.add_axes([0.02, 0, 0.96, leg_mm / height])
    lg.axis("off")
    order = [c for c in [c.lower() for c in CATEGORIES] if c in used] + \
            [c for c in used if c not in [x.lower() for x in CATEGORIES]]
    names = {c.lower(): l for c, l in LABELS.items()}
    handles = [Patch(fc=cat_col[c], label=names.get(c, c[:1].upper() + c[1:])) for c in order]
    if hl_found or hl_amg:
        what = hl_found + (["AMG"] if hl_amg else [])
        handles.append(Patch(fc=pal["highlight"], label=f"Highlighted ({', '.join(what)})"))
    if grey_host:
        handles.append(Patch(fc=HOST_FILL, ec=HOST_EDGE, label="Host gene"))
    handles += [Rectangle((0, 0), 1, 1, fc=ELEMENT_COLOURS[k], label=ELEMENT_LABELS.get(k, k.capitalize()))
                for k in kinds]
    if handles:
        lg.legend(handles=handles, loc="upper left", bbox_to_anchor=(0, 1), ncol=ncol, frameon=False,
                  fontsize=5.8, handlelength=1.4, handleheight=0.9, columnspacing=1.2,
                  labelspacing=0.45, handler_map={Patch: ArrowHandler(), Rectangle: HandlerPatch()})
    if has_links:
        cb_ax = lg.inset_axes([0.80, 0.62, 0.18, 0.09])
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cb_ax,
                          orientation="horizontal")
        cb.set_ticks([cfg["min_identity"], (cfg["min_identity"] + 100) / 2, 100])
        cb.ax.tick_params(labelsize=5.5, length=1.5, width=0.4)
        cb.outline.set_linewidth(0.35)
        cb.set_label(f"{cfg['compare']} identity (%)", fontsize=5.8, labelpad=1.5)
    # where each row lies, as (bottom, top) in inches from the bottom of the figure, so the window
    # can tell which genome was clicked
    if tinfo:
        tax = fig.add_axes([0.02, leg_mm / height, tree_frac - 0.02, genes_mm / height])
        draw_tree(tax, tinfo, Y, ybot, ytop, INK, INK2)
        for x, letter in ((0.0, "A"), (tree_frac + 0.004, "B")):
            ax.text(x, ytop, letter, transform=edge, ha="left", va="top", fontsize=9, fontweight="bold",
                    color=INK)
    fig.mobiskua_order = row_order        # cfg['genomes'] index of each row, top to bottom
    fig.mobiskua_rows = [tuple(ax.transData.transform((0, y + d))[1] / fig.dpi for d in (-0.45, 0.45))
                         for y in Y]
    return fig


def save_figure(cfg, log=print):
    """Draw, save the figure and write its .mobiskua.json next to it."""
    fig = draw(cfg, log)
    out = cfg["output"]
    fig.savefig(out, dpi=600)
    plt.close(fig)
    project = save_project(cfg, out)
    log(f"Done: {out}  (options in {project})")
    return out
