"""Tk window: genome list, options, live preview and saving."""
import os, tempfile, threading

import matplotlib.pyplot as plt
from PIL import Image, ImageTk

from .config import DEFAULTS, load_project, new_genome, parse_region, to_command
from .elements import (KINDS, attach, element, read_gbk_elements, read_table, rename_by_sequence,
                       split_rows, write_table)
from .genbank import count_cds
from .homology import BLAST_HELP, blast_exe
from .palettes import PALETTES
from .plot import MM, draw, save_figure
from .records import records
from .tree import GENE_CONTENT, layout

APP = "MobiSkua"


def launch(cfg):
    import tkinter as tk
    from tkinter import ttk, filedialog, messagebox, simpledialog

    root = tk.Tk()
    root.title(APP)
    root.geometry("1400x860")
    genomes = [dict(g) for g in cfg["genomes"]]

    COLOUR_BY = {"Automatic": "auto", "PHROG category": "phrog",
                 "Category from product name": "product", "GenBank colour (/colour)": "colour",
                 "All grey": "grey"}
    COMPARE = {"tblastx (protein, recommended)": "tblastx", "blastn (DNA, faster)": "blastn",
               "No comparison": "none"}
    LABELS = {"Highlighted only": "highlighted", "Highlighted + genes with a function": "all",
              "None": "none"}
    HOST = {"Grey": "grey", "In their colour": "colour"}
    label_of = lambda d, v: next((k for k, x in d.items() if x == v), list(d)[0])

    var = dict(colour_by=tk.StringVar(value=label_of(COLOUR_BY, cfg["colour_by"])),
               compare=tk.StringVar(value=label_of(COMPARE, cfg["compare"])),
               labels=tk.StringVar(value=label_of(LABELS, cfg["labels"])),
               highlight=tk.StringVar(value=cfg["highlight"]), align=tk.StringVar(value=cfg["align"]),
               title=tk.StringVar(value=cfg["title"]), palette=tk.StringVar(value=cfg["palette"]),
               min_identity=tk.IntVar(value=cfg["min_identity"]),
               min_length=tk.IntVar(value=cfg["min_length"]),
               width_mm=tk.IntVar(value=cfg["width_mm"]),
               highlight_amg=tk.BooleanVar(value=cfg["highlight_amg"]),
               between_groups=tk.BooleanVar(value=cfg["between_groups"]),
               flank_kb=tk.StringVar(value="" if cfg.get("flank_kb") is None else f"{cfg['flank_kb']:g}"),
               host_genes=tk.StringVar(value=label_of(HOST, cfg.get("host_genes", "grey"))),
               tree=tk.StringVar(value=cfg.get("tree") or ""),
               ladderize=tk.BooleanVar(value=bool(cfg.get("ladderize"))),
               output=tk.StringVar(value=os.path.abspath(cfg["output"])))
    status = tk.StringVar(value="Add your GenBank files (.gbk, .gbff, .gz) to start.")

    def read_cfg():
        c = dict(DEFAULTS)
        c.update(genomes=[{k: v for k, v in g.items() if not k.startswith("_")} for g in genomes],
                 colour_by=COLOUR_BY[var["colour_by"].get()], compare=COMPARE[var["compare"].get()],
                 labels=LABELS[var["labels"].get()], highlight=var["highlight"].get(),
                 align=var["align"].get(), title=var["title"].get(), palette=var["palette"].get(),
                 min_identity=var["min_identity"].get(), min_length=var["min_length"].get(),
                 width_mm=var["width_mm"].get(), highlight_amg=var["highlight_amg"].get(),
                 between_groups=var["between_groups"].get(), output=var["output"].get(),
                 flank_kb=flank_kb(), host_genes=HOST[var["host_genes"].get()],
                 tree=var["tree"].get().strip(), ladderize=var["ladderize"].get())
        if c["tree"] and c["tree"] != "genes" and not os.path.exists(c["tree"]):
            raise ValueError(f"Tree file not found: {c['tree']}")
        return c

    def flank_kb():
        t = var["flank_kb"].get().replace(",", ".").strip()
        try:
            return float(t) if t else None
        except ValueError:
            raise ValueError("Host flank must be a number of kb, e.g. 5, or empty.")

    # --- left panel ---
    left = ttk.Frame(root, padding=8)
    left.pack(side="left", fill="y")

    ttk.Label(left, text="1. Genomes (top to bottom)", font=("", 10, "bold")).pack(anchor="w")
    table = ttk.Treeview(left, columns=("group", "name", "species", "region", "rev", "cds", "mge"),
                         show="headings", height=10, selectmode="extended")
    for c, t, w in [("group", "Group", 110), ("name", "Name", 160), ("species", "Species", 105),
                    ("region", "Region", 90), ("rev", "Rev.", 35), ("cds", "CDS", 40), ("mge", "MGEs", 42)]:
        table.heading(c, text=t)
        table.column(c, width=w, anchor="center" if c in ("region", "rev", "cds", "mge") else "w")
    table.pack(fill="x", pady=(4, 2))

    def row_name(g):
        return g.get("name") or g.get("record") or os.path.splitext(os.path.basename(g["file"]))[0]

    def refresh(sel=None):
        table.delete(*table.get_children())
        for i, g in enumerate(genomes):
            if g.get("_cds_of") != g.get("record"):        # rows split from a multi-contig file
                g["_cds"], g["_cds_of"] = count_cds(g["file"], g.get("record")), g.get("record")
            reg = f"{g['start']}-{g['end']}" if g.get("start") or g.get("end") else "whole"
            table.insert("", "end", iid=str(i), values=(g.get("group") or "", row_name(g),
                                                        g.get("species") or "", reg,
                                                        "yes" if g.get("reverse") else "",
                                                        g.get("_cds", ""), len(g.get("elements") or []) or ""))
        if sel is not None and 0 <= sel < len(genomes):
            table.selection_set(str(sel))
        refresh_elements()

    def selected():
        s = table.selection()
        if not s:
            messagebox.showinfo(APP, "First select a genome in the list.")
            return None
        return int(s[0])

    def selected_many():
        s = [int(x) for x in table.selection()]
        if not s:
            messagebox.showinfo(APP, "First select one or more genomes in the list\n"
                                "(Ctrl or Shift + click to choose several).")
        return s

    def set_field(field, title_, question):
        s = selected_many()
        if not s:
            return
        t = simpledialog.askstring(title_, question, initialvalue=genomes[s[0]].get(field) or "",
                                   parent=root)
        if t is not None:
            for i in s:
                genomes[i][field] = t.strip()
            refresh()
            for i in s:
                table.selection_add(str(i))

    def add():
        paths = filedialog.askopenfilenames(title="Choose GenBank files",
                                            filetypes=[("GenBank", "*.gbk *.gb *.gbf *.gbff *.genbank "
                                                                   "*.gbk.gz *.gb.gz *.gbff.gz"),
                                                       ("All", "*")])
        for p in paths:
            try:
                recs = records(p)
                record = None
                if len(recs) > 1:       # a whole annotated assembly: ask which contig
                    shown = ", ".join(r.id for r in recs[:8]) + (", ..." if len(recs) > 8 else "")
                    record = simpledialog.askstring(
                        APP, f"{os.path.basename(p)} holds {len(recs)} contigs ({shown}).\n"
                             "Which one should be drawn?\n\n"
                             "Leave it empty to draw the contigs carrying mobile elements,\n"
                             "once you load an element table (geNomad, CheckV, ISEScan...).", initialvalue=recs[0].id,
                        parent=root)
                    if record is None:
                        continue
                    record = record.strip() or None
                genomes.append(new_genome(p, record=record))
            except Exception as e:
                messagebox.showerror(APP, f"Could not read {os.path.basename(p)}:\n{e}")
        refresh(len(genomes) - 1)

    def move(d):
        i = selected()
        if i is None or not 0 <= i + d < len(genomes):
            return
        genomes[i], genomes[i + d] = genomes[i + d], genomes[i]
        refresh(i + d)

    def remove():
        i = selected()
        if i is not None:
            genomes.pop(i)
            refresh(min(i, len(genomes) - 1))

    def reverse():
        i = selected()
        if i is not None:
            genomes[i]["reverse"] = not genomes[i].get("reverse")
            refresh(i)

    def region():
        i = selected()
        if i is None:
            return
        g = genomes[i]
        cur = f"{g['start']}-{g['end']}" if g.get("start") else ""
        t = simpledialog.askstring("Region", "Region to draw in bp, e.g. 53834-84706\n"
                                   "(empty = whole genome)", initialvalue=cur, parent=root)
        if t is None:
            return
        try:
            g["start"], g["end"] = parse_region(t)
        except ValueError:
            messagebox.showerror(APP, "Write the region as start-end, e.g. 1000-25000")
        refresh(i)

    def rename():
        i = selected()
        if i is None:
            return
        t = simpledialog.askstring("Name", "Name shown in the figure:",
                                   initialvalue=genomes[i].get("name") or
                                   os.path.splitext(os.path.basename(genomes[i]["file"]))[0], parent=root)
        if t is not None:
            genomes[i]["name"] = t.strip()
            refresh(i)

    btns = ttk.Frame(left)
    btns.pack(fill="x")
    for t, fn in [("Add...", add), ("Remove", remove), ("Up", lambda: move(-1)), ("Down", lambda: move(1))]:
        ttk.Button(btns, text=t, command=fn, width=8 if len(t) > 4 else 6).pack(side="left", padx=1)
    btns2 = ttk.Frame(left)
    btns2.pack(fill="x", pady=(2, 0))
    for t, fn in [("Reverse", reverse), ("Region...", region), ("Rename...", rename),
                  ("Species...", lambda: set_field("species", "Species", "Species (written in italics),\n"
                                                  "e.g. Poa annua or P. annua. Empty = no species.")),
                  ("Group...", lambda: set_field("group", "Group", "Group title for the selected genomes.\n"
                                                "Consecutive genomes with the same title form a group.\n"
                                                "Empty = no group."))]:
        ttk.Button(btns2, text=t, command=fn).pack(side="left", padx=1)
    ttk.Label(left, text="Tip: Ctrl/Shift + click selects several genomes to give them the same group "
                         "or species.", foreground="#777", font=("", 8)).pack(anchor="w")
    table.bind("<Double-1>", lambda e: rename())

    ttk.Label(left, text="2. Options", font=("", 10, "bold")).pack(anchor="w", pady=(10, 2))
    tabs = ttk.Notebook(left)
    tabs.pack(fill="x")
    op = ttk.Frame(tabs, padding=6)
    mge = ttk.Frame(tabs, padding=6)
    tabs.add(op, text="Figure")
    tabs.add(mge, text="Mobile elements")
    tree_tab = ttk.Frame(tabs, padding=6)
    tabs.add(tree_tab, text="Tree")
    row = [0]

    def field(text, widget, hint=""):
        ttk.Label(op, text=text).grid(row=row[0], column=0, sticky="w", pady=2)
        widget.grid(row=row[0], column=1, sticky="we", pady=2)
        if hint:
            row[0] += 1
            ttk.Label(op, text=hint, foreground="#777", font=("", 8)).grid(row=row[0], column=1,
                                                                         sticky="w")
        row[0] += 1

    op.columnconfigure(1, weight=1)
    field("Genes to highlight", ttk.Entry(op, textvariable=var["highlight"], width=30),
          "names or locus_tags separated by commas, e.g. cysH, phoH")
    field("", ttk.Checkbutton(op, text="Also highlight genes with /amg", variable=var["highlight_amg"]))
    field("Align on gene", ttk.Entry(op, textvariable=var["align"], width=30),
          "leave empty to left-align")
    field("", ttk.Checkbutton(op, text="Also compare between different groups",
                              variable=var["between_groups"]))
    field("Colour by", ttk.Combobox(op, textvariable=var["colour_by"], values=list(COLOUR_BY),
                                    state="readonly"))
    field("Palette", ttk.Combobox(op, textvariable=var["palette"], values=list(PALETTES), state="readonly"))
    field("Comparison", ttk.Combobox(op, textvariable=var["compare"], values=list(COMPARE),
                                     state="readonly"))
    field("Minimum identity (%)", ttk.Spinbox(op, from_=0, to=100, increment=5,
                                              textvariable=var["min_identity"], width=6))
    field("Minimum hit length", ttk.Spinbox(op, from_=0, to=5000, increment=10,
                                            textvariable=var["min_length"], width=6),
          "aa for tblastx, bp for blastn")
    field("Labels", ttk.Combobox(op, textvariable=var["labels"], values=list(LABELS), state="readonly"))
    field("Title (optional)", ttk.Entry(op, textvariable=var["title"], width=30))
    field("Width (mm)", ttk.Spinbox(op, from_=80, to=400, increment=5, textvariable=var["width_mm"],
                                    width=6), "89 = one column, 183 = two columns")

    def choose_tree():
        r = filedialog.askopenfilename(title="Choose a Newick tree",
                                       filetypes=[("Newick", "*.nwk *.newick *.tree *.tre *.treefile *.txt"),
                                                  ("All", "*")])
        if r:
            var["tree"].set(r)

    def apply_tree_order(*_):
        """Put the genome list in the tree's order as soon as the tree is chosen, so the list and
        the figure agree before anything is drawn. A Newick file is read in a moment; a gene-content
        tree needs blastp, so that one waits for the drawing (see preview)."""
        source = var["tree"].get().strip()
        if len(genomes) < 2 or source in ("", GENE_CONTENT) or not os.path.isfile(source):
            return
        try:
            order, info = layout(dict(DEFAULTS, genomes=genomes, tree=source,
                                      ladderize=var["ladderize"].get()), log=status.set)
        except Exception as e:                   # a file that is not a tree: the drawing says so
            status.set(f"Could not read the tree: {e}")
            return
        if info and order != list(range(len(genomes))):
            genomes[:] = [genomes[i] for i in order]
            refresh()

    # --- tree tab: panel A ---
    ttk.Label(tree_tab, text="Draw a tree beside the genomes (panel A); the rows follow its leaves.",
              wraplength=520, justify="left").pack(anchor="w")
    tree_box = ttk.Frame(tree_tab)
    tree_box.pack(fill="x", pady=6)
    ttk.Label(tree_box, text="Tree").pack(side="left", padx=(0, 4))
    ttk.Entry(tree_box, textvariable=var["tree"], width=22).pack(side="left", fill="x", expand=True)
    for t, fn in [("Newick file...", choose_tree), ("Gene content", lambda: var["tree"].set("genes")),
                  ("None", lambda: var["tree"].set(""))]:
        ttk.Button(tree_box, text=t, command=fn).pack(side="left", padx=(2, 0))
    ttk.Checkbutton(tree_tab, text="Ladderize the tree", variable=var["ladderize"]).pack(anchor="w")
    for v in ("tree", "ladderize"):
        var[v].trace_add("write", apply_tree_order)
    ttk.Label(tree_tab, foreground="#777", font=("", 8), justify="left", wraplength=520,
              text="Newick file (IQ-TREE, RAxML, FastTree...): leaves are matched to genomes by the name "
                   "shown, the record id or the file name. Leaves without a genome are left out; genomes "
                   "without a leaf go below the tree.\n\nGene content: a dendrogram (UPGMA) on the share of "
                   "homologous gene families between genomes, found with blastp. It groups genomes by "
                   "the genes they share; it is not a phylogeny.\n\nWith a tree, Up and Down do not "
                   "change the order: the tree does. The list above follows a Newick file as soon as "
                   "you choose it, and a gene-content tree once the figure is drawn, since that one "
                   "has to be built with blastp first.").pack(anchor="w", pady=(6, 0))

    # --- mobile elements tab ---
    assemblies = []          # FASTA files the detectors ran on, to match renamed contigs
    etable = ttk.Treeview(mge, columns=("row", "kind", "start", "end", "label", "source"),
                          show="headings", height=6, selectmode="extended")
    for c, t, w in [("row", "Row", 150), ("kind", "Kind", 70), ("start", "Start", 70), ("end", "End", 70),
                    ("label", "Label", 90), ("source", "From", 70)]:
        etable.heading(c, text=t)
        etable.column(c, width=w, anchor="w" if c in ("row", "label") else "center")
    etable.pack(fill="x")

    def refresh_elements():
        etable.delete(*etable.get_children())
        for i, g in enumerate(genomes):
            for j, el in enumerate(g.get("elements") or []):
                etable.insert("", "end", iid=f"{i}:{j}", values=(row_name(g), el["kind"], el["start"], el["end"],
                                                               el.get("label", ""), el.get("source", "")))

    def place(found, what):
        """Put elements read from tables or GenBank files on their rows."""
        if not genomes:
            messagebox.showinfo(APP, "Add the genomes first.")
            return
        if not found:
            status.set(f"No mobile elements in {what}.")
            return
        if assemblies:
            rename_by_sequence(found, assemblies, genomes)
        genomes[:] = split_rows(genomes, found)[0]
        unplaced = attach(genomes, found)
        if unplaced and messagebox.askyesno(
                APP, f"{len(unplaced)} element(s) lie on contigs not among the rows, e.g. "
                     f"{unplaced[0]['contig']}.\n\nIf the annotator renamed the contigs, choose the "
                     "FASTA the table refers to and MobiSkua will match them by sequence.\n\n"
                     "Choose that FASTA now?"):
            fasta = filedialog.askopenfilename(title="Assembly the table refers to",
                                               filetypes=[("FASTA", "*.fna *.fa *.fasta *.fas *.gz"),
                                                          ("All", "*")])
            if fasta:
                assemblies.append(fasta)
                rename_by_sequence(unplaced, [fasta], genomes)
                genomes[:] = split_rows(genomes, unplaced)[0]
                unplaced = attach(genomes, unplaced)
        refresh()
        status.set(f"{len(found) - len(unplaced)} element(s) from {what} placed"
                   + (f"; {len(unplaced)} on contigs not among the rows." if unplaced else "."))

    def load_tables():
        paths = filedialog.askopenfilenames(
            title="Tables with element coordinates",
            filetypes=[("Tables", "*.tsv *.txt *.csv *.bed"), ("All", "*")])
        try:
            place([el for p in paths for el in read_table(p)], f"{len(paths)} table(s)")
        except Exception as e:
            messagebox.showerror(APP, f"Could not read the table:\n{e}")

    def from_genbank():
        found = [el for f in dict.fromkeys(g["file"] for g in genomes) for el in read_gbk_elements(f)]
        place(found, "the GenBank annotations")

    def find_by_sequence():
        """Build the element table here: blast reference sequences against the rows' contigs."""
        from . import search
        if not genomes:
            messagebox.showinfo(APP, "Add the genomes first.")
            return
        if not blast_exe("blastn"):
            messagebox.showerror(APP, f"blastn was not found, so MobiSkua cannot search.\n\n{BLAST_HELP}")
            return
        paths = filedialog.askopenfilenames(
            title="Reference sequences to look for (FASTA)",
            filetypes=[("FASTA", "*.fa *.fasta *.fna *.fas *.fst *.gz"), ("All", "*")])
        if not paths:
            return
        d = tk.Toplevel(root)
        d.title("Find elements by sequence")
        d.transient(root)
        d.grab_set()
        ttk.Label(d, text=f"{len(paths)} FASTA file(s), {len(genomes)} row(s)",
                  font=("", 9, "bold")).grid(row=0, column=0, columnspan=2, sticky="w", padx=8, pady=(8, 4))
        FROM_HEADER = "From the FASTA description"
        fields = dict(kind=tk.StringVar(value=FROM_HEADER),
                      identity=tk.StringVar(value=f"{search.IDENTITY:g}"),
                      length=tk.StringVar(value=str(search.MIN_LENGTH)))
        for r, (k, t) in enumerate([("kind", "Kind"), ("identity", "Least identity (%)"),
                                    ("length", "Least hit length (bp)")], 1):
            ttk.Label(d, text=t).grid(row=r, column=0, sticky="w", padx=8, pady=2)
            w = (ttk.Combobox(d, textvariable=fields[k], values=[FROM_HEADER, *KINDS],
                              state="readonly", width=24) if k == "kind"
                 else ttk.Entry(d, textvariable=fields[k], width=26))
            w.grid(row=r, column=1, sticky="we", padx=8, pady=2)
        ttk.Label(d, text="Each hit becomes an element labelled with the FASTA id; a partial hit says\n"
                          "which part was found, e.g. Tn7 (8219-14067). The description may name the\n"
                          "kind ('>Tn7 transposon'). Lower the least hit length to catch an element\n"
                          "broken into short pieces by an insertion.",
                  foreground="#777", font=("", 8), justify="left").grid(
            row=4, column=0, columnspan=2, padx=8, pady=(4, 0), sticky="w")

        def ok():
            try:
                identity, length = float(fields["identity"].get()), int(fields["length"].get())
            except ValueError:
                messagebox.showerror(APP, "Identity and hit length must be numbers.", parent=d)
                return
            kind = None if fields["kind"].get() == FROM_HEADER else fields["kind"].get()
            d.destroy()
            status.set("Searching with blastn...")
            root.config(cursor="watch")
            root.update()
            try:
                found = search.find(list(paths), [g["file"] for g in genomes], identity, length, kind)
            except Exception as e:
                messagebox.showerror(APP, f"The search failed:\n{e}")
                status.set("")
                return
            finally:
                root.config(cursor="")
            place(found, "blastn")

        b = ttk.Frame(d)
        b.grid(row=5, column=0, columnspan=2, pady=8)
        ttk.Button(b, text="Search", command=ok).pack(side="left", padx=4)
        ttk.Button(b, text="Cancel", command=d.destroy).pack(side="left", padx=4)
        d.bind("<Return>", lambda e: ok())

    def save_elements():
        if not any(g.get("elements") for g in genomes):
            messagebox.showinfo(APP, "There are no mobile elements to save yet.")
            return
        path = filedialog.asksaveasfilename(
            title="Save the element table", defaultextension=".tsv", initialfile="elements.tsv",
            filetypes=[("Tab-separated table", "*.tsv"), ("All", "*")])
        if not path:
            return
        try:
            n = write_table(path, genomes)
        except Exception as e:
            messagebox.showerror(APP, f"Could not write the table:\n{e}")
            return
        status.set(f"{n} element(s) written to {os.path.basename(path)}.")

    def add_element():
        i = selected()
        if i is None:
            return
        d = tk.Toplevel(root)
        d.title("Add a mobile element")
        d.transient(root)
        d.grab_set()
        ttk.Label(d, text=f"Row: {row_name(genomes[i])}", font=("", 9, "bold")).grid(
            row=0, column=0, columnspan=2, sticky="w", padx=8, pady=(8, 4))
        fields = dict(start=tk.StringVar(), end=tk.StringVar(), kind=tk.StringVar(value="provirus"),
                      label=tk.StringVar())
        for r, (k, t) in enumerate([("start", "Start (bp)"), ("end", "End (bp)"), ("kind", "Kind"),
                                    ("label", "Label (optional)")], 1):
            ttk.Label(d, text=t).grid(row=r, column=0, sticky="w", padx=8, pady=2)
            w = (ttk.Combobox(d, textvariable=fields[k], values=KINDS, state="readonly", width=14)
                 if k == "kind" else ttk.Entry(d, textvariable=fields[k], width=16))
            w.grid(row=r, column=1, sticky="we", padx=8, pady=2)
        ttk.Label(d, text="Coordinates on the whole contig, as in geNomad or CheckV.",
                  foreground="#777", font=("", 8)).grid(row=5, column=0, columnspan=2, padx=8, sticky="w")

        def ok():
            try:
                el = element("", fields["start"].get().replace(",", ""), fields["end"].get().replace(",", ""),
                             fields["kind"].get(), source="user", label=fields["label"].get().strip())
            except ValueError as e:
                messagebox.showerror(APP, f"Check the coordinates:\n{e}", parent=d)
                return
            genomes[i].setdefault("elements", []).append({k: v for k, v in el.items() if k != "contig"})
            d.destroy()
            refresh(i)

        b = ttk.Frame(d)
        b.grid(row=6, column=0, columnspan=2, pady=8)
        ttk.Button(b, text="Add", command=ok).pack(side="left", padx=4)
        ttk.Button(b, text="Cancel", command=d.destroy).pack(side="left", padx=4)
        d.bind("<Return>", lambda e: ok())

    def remove_elements(every=False):
        picked = etable.get_children() if every else etable.selection()
        if not picked:
            messagebox.showinfo(APP, "First select one or more elements in the list.")
            return
        if every and not messagebox.askyesno(APP, f"Remove all {len(picked)} mobile elements?"):
            return
        for key in sorted(picked, key=lambda k: [int(x) for x in k.split(":")], reverse=True):
            i, j = (int(x) for x in key.split(":"))
            genomes[i]["elements"].pop(j)
        refresh()

    eb = ttk.Frame(mge)
    eb.pack(fill="x", pady=(4, 0))
    for t, fn in [("Load table...", load_tables), ("Find by sequence...", find_by_sequence),
                  ("From GenBank", from_genbank), ("Add by hand...", add_element)]:
        ttk.Button(eb, text=t, command=fn).pack(side="left", padx=1)
    eb2 = ttk.Frame(mge)
    eb2.pack(fill="x", pady=(2, 0))
    ttk.Button(eb2, text="Save table...", command=save_elements).pack(side="left", padx=1)
    ttk.Button(eb2, text="Remove", command=remove_elements).pack(side="left", padx=1)
    ttk.Button(eb2, text="Remove all", command=lambda: remove_elements(True)).pack(side="left", padx=1)
    ttk.Label(mge, text="Load table: any table with contig, start, end (kind, label, genome optional), a BED\n"
                        "file, or the output of an MGE detector (geNomad, CheckV, ISEScan, IntegronFinder,\n"
                        "MOB-suite). Find by sequence: blast a reference (a transposon, an IS, a plasmid)\n"
                        "against the contigs and keep every hit. From GenBank: elements annotated in the\n"
                        "files. Add by hand: for the genome selected above. Save table: the list as a .tsv,\n"
                        "which Load table reads back.",
              foreground="#777", font=("", 8)).pack(anchor="w", pady=(4, 6))
    mo = ttk.Frame(mge)
    mo.pack(fill="x")
    ttk.Label(mo, text="Host flank (kb)").grid(row=0, column=0, sticky="w", pady=2)
    ttk.Entry(mo, textvariable=var["flank_kb"], width=8).grid(row=0, column=1, sticky="w", padx=6)
    ttk.Label(mo, text="empty = whole contig; e.g. 5 = elements ± 5 kb", foreground="#777",
              font=("", 8)).grid(row=0, column=2, sticky="w")
    ttk.Label(mo, text="Host genes").grid(row=1, column=0, sticky="w", pady=2)
    ttk.Combobox(mo, textvariable=var["host_genes"], values=list(HOST), state="readonly", width=14).grid(
        row=1, column=1, columnspan=2, sticky="w", padx=6)

    ttk.Label(left, text="3. Save", font=("", 10, "bold")).pack(anchor="w", pady=(10, 2))
    out = ttk.Frame(left)
    out.pack(fill="x")
    ttk.Entry(out, textvariable=var["output"]).pack(side="left", fill="x", expand=True)

    def choose_output():
        r = filedialog.asksaveasfilename(defaultextension=".svg", initialfile=os.path.basename(
            var["output"].get()), filetypes=[("SVG", "*.svg"), ("PDF", "*.pdf"), ("PNG", "*.png")])
        if r:
            var["output"].set(r)

    ttk.Button(out, text="...", width=3, command=choose_output).pack(side="left")

    actions = ttk.Frame(left)
    actions.pack(fill="x", pady=(10, 0))

    # --- preview ---
    right = ttk.Frame(root, padding=(0, 8, 8, 28))
    right.pack(side="left", fill="both", expand=True)
    zoombar = ttk.Frame(right)
    zoombar.pack(fill="x", pady=(0, 4))
    view = ttk.Frame(right)
    view.pack(fill="both", expand=True)
    canvas = tk.Canvas(view, bg="#eeeeee", highlightthickness=0, cursor="fleur")
    sy = ttk.Scrollbar(view, orient="vertical", command=canvas.yview)
    sx = ttk.Scrollbar(view, orient="horizontal", command=canvas.xview)
    canvas.configure(yscrollcommand=sy.set, xscrollcommand=sx.set)
    sy.pack(side="right", fill="y")
    sx.pack(side="bottom", fill="x")
    canvas.pack(fill="both", expand=True)
    ttk.Label(root, textvariable=status, relief="sunken", anchor="w", padding=3).place(
        relx=0, rely=1, anchor="sw", relwidth=1)

    # The preview is drawn at OVERSAMPLE times the width that fits the panel, so zooming in up to
    # that factor stays sharp. zoom = 1 fits the panel width.
    OVERSAMPLE, ZOOM_MIN, ZOOM_MAX, PAD = 3, 0.25, 6.0, 10
    image = dict(base=None, tk=None, fit_width=1, zoom=1.0)
    zoom_text = tk.StringVar(value="100%")

    def show_image(anchor=None):
        """Draw the preview at the current zoom; anchor=(x, y) on the canvas stays in place."""
        base = image["base"]
        if base is None:
            return
        before = None
        if anchor and image["tk"] is not None:
            w0, h0 = image["tk"].width(), image["tk"].height()
            before = ((canvas.canvasx(anchor[0]) - PAD) / w0, (canvas.canvasy(anchor[1]) - PAD) / h0)
        w = max(int(image["fit_width"] * image["zoom"]), 50)
        h = max(int(base.height * w / base.width), 20)
        image["tk"] = ImageTk.PhotoImage(base.resize((w, h), Image.LANCZOS))
        canvas.delete("all")
        canvas.create_image(PAD, PAD, image=image["tk"], anchor="nw")
        canvas.configure(scrollregion=(0, 0, w + 2 * PAD, h + 2 * PAD))
        zoom_text.set(f"{image['zoom'] * 100:.0f}%")
        if before:
            canvas.xview_moveto(max(0, (PAD + before[0] * w - anchor[0]) / (w + 2 * PAD)))
            canvas.yview_moveto(max(0, (PAD + before[1] * h - anchor[1]) / (h + 2 * PAD)))

    def set_zoom(z, anchor=None):
        image["zoom"] = min(max(z, ZOOM_MIN), ZOOM_MAX)
        show_image(anchor)

    def fit():
        image["fit_width"] = max(canvas.winfo_width() - 2 * PAD, 200)
        set_zoom(1.0)
        canvas.xview_moveto(0)
        canvas.yview_moveto(0)

    for t, fn in [("-", lambda: set_zoom(image["zoom"] / 1.25)), ("+", lambda: set_zoom(image["zoom"] * 1.25)),
                  ("Fit", fit)]:
        ttk.Button(zoombar, text=t, width=4 if len(t) == 1 else 5, command=fn).pack(side="left", padx=1)
    ttk.Label(zoombar, textvariable=zoom_text, width=6).pack(side="left", padx=(6, 0))
    ttk.Label(zoombar, text="Ctrl + wheel: zoom    wheel / Shift + wheel: scroll    drag: move    "
                            "double-click a genome: reverse it",
              foreground="#777", font=("", 8)).pack(side="left", padx=10)

    def wheel(event, axis, step):
        if event.state & 0x0004:                              # Ctrl held: zoom at the cursor
            set_zoom(image["zoom"] * (1.25 if step < 0 else 0.8), (event.x, event.y))
        elif axis == "x" or event.state & 0x0001:            # Shift held: sideways
            canvas.xview_scroll(step, "units")
        else:
            canvas.yview_scroll(step, "units")

    canvas.bind("<Button-4>", lambda e: wheel(e, "y", -1))  # Linux
    canvas.bind("<Button-5>", lambda e: wheel(e, "y", 1))
    canvas.bind("<MouseWheel>", lambda e: wheel(e, "y", -1 if e.delta > 0 else 1))  # Windows, macOS
    def row_at(event):
        """Index of the genome under the pointer in the preview, or None."""
        if image["tk"] is None or not image.get("rows"):
            return None
        scale = image["base"].height / image["tk"].height()
        x, y = canvas.canvasx(event.x) - PAD, (canvas.canvasy(event.y) - PAD) * scale
        if not 0 <= x <= image["tk"].width():
            return None
        return next((i for i, (top, bottom) in enumerate(image["rows"]) if top <= y <= bottom), None)

    def hover(event):
        canvas.delete("hover")
        i = row_at(event)
        if i is None or image.get("ids") != [id(g) for g in genomes]:
            canvas.configure(cursor="fleur")
            return
        scale = image["tk"].height() / image["base"].height
        top, bottom = image["rows"][i]
        canvas.create_rectangle(PAD, PAD + top * scale, PAD + image["tk"].width(), PAD + bottom * scale,
                                outline="#d0632b", dash=(4, 3), width=1.5, tags="hover")
        canvas.configure(cursor="hand2")
        status.set(f"Double-click to {'undo the reversal of' if genomes[i].get('reverse') else 'reverse'} "
                   f"{row_name(genomes[i])}.")

    def flip(event):
        i = row_at(event)
        if i is None or actions.winfo_children()[0].instate(["disabled"]):   # still drawing
            return
        if image.get("ids") != [id(g) for g in genomes]:
            status.set("The genome list changed since the preview: press Preview first.")
            return
        genomes[i]["reverse"] = not genomes[i].get("reverse")
        refresh(i)
        preview()

    canvas.bind("<Motion>", hover)
    canvas.bind("<Leave>", lambda e: canvas.delete("hover"))
    canvas.bind("<Double-Button-1>", flip)
    canvas.bind("<ButtonPress-1>", lambda e: canvas.scan_mark(e.x, e.y))
    canvas.bind("<B1-Motion>", lambda e: canvas.scan_dragto(e.x, e.y, gain=1))

    def run(task, on_done):
        result, messages = {}, []

        def worker():
            try:
                result["ok"] = task(messages.append)
            except Exception as e:
                result["error"] = e

        threading.Thread(target=worker, daemon=True).start()
        for b in actions.winfo_children():
            b.state(["disabled"])

        def poll():
            if messages:
                status.set(messages[-1])
            if not result:
                root.after(150, poll)
                return
            for b in actions.winfo_children():
                b.state(["!disabled"])
            if "error" in result:
                status.set("Error.")
                messagebox.showerror(APP, str(result["error"]))
            else:
                on_done(result["ok"])
                warnings = list(dict.fromkeys(m for m in messages if m.startswith("Warning")))
                if warnings:
                    messagebox.showwarning(APP, "\n\n".join(w.replace("Warning: ", "", 1) for w in warnings))

        poll()

    def checked_cfg():
        try:
            return read_cfg()
        except ValueError as e:
            messagebox.showerror(APP, str(e))
            return None

    def preview():
        c = checked_cfg()
        if c is None:
            return
        width_px = max(canvas.winfo_width() - 2 * PAD, 400)
        png = os.path.join(tempfile.gettempdir(), f"mobiskua_preview_{os.getpid()}.png")

        shown = [id(g) for g in genomes]       # to tell whether the rows still match the list

        def task(log):
            fig = draw(c, log)
            dpi = OVERSAMPLE * width_px / (c["width_mm"] * MM * 1.2)
            # crop as savefig would, but with a known box, to map clicks back to rows
            box = fig.get_tightbbox(fig.canvas.get_renderer()).padded(plt.rcParams["savefig.pad_inches"])
            fig.savefig(png, dpi=dpi, bbox_inches=box)
            rows = [((box.y1 - top) * dpi, (box.y1 - bottom) * dpi) for bottom, top in fig.mobiskua_rows]
            order = fig.mobiskua_order
            plt.close(fig)
            return png, rows, order

        def show(result):
            p, rows, order = result
            nonlocal shown
            if order != list(range(len(order))) and shown == [id(g) for g in genomes]:
                # the tree set the order: the list follows it, so rows and genomes stay in step
                genomes[:] = [genomes[i] for i in order]
                shown = [id(g) for g in genomes]
                refresh()
            with Image.open(p) as im:
                image["base"] = im.convert("RGB")
            image["fit_width"] = width_px
            image["rows"], image["ids"] = rows, shown
            show_image()
            status.set("Preview ready. Double-click a genome to reverse it; \"Save figure\" saves it.")

        status.set("Drawing...")
        run(task, show)

    def save():
        c = checked_cfg()
        if c is None:
            return
        run(lambda log: save_figure(c, log), lambda s: (status.set(
            f"Saved: {s}   (and its options in .mobiskua.json)"), preview()))

    def open_project():
        r = filedialog.askopenfilename(filetypes=[("MobiSkua project", "*.mobiskua.json *.json")])
        if not r:
            return
        root.destroy()
        launch(load_project(r))

    def show_command():
        c = checked_cfg()
        if c is None:
            return
        txt = to_command(c)
        root.clipboard_clear()
        root.clipboard_append(txt)
        messagebox.showinfo("Equivalent command (copied)", txt)

    def export_dialog():
        c = checked_cfg()
        if c is None:
            return
        if not c["genomes"]:
            messagebox.showerror(APP, "Add genomes first.")
            return
        from .export import export
        win = tk.Toplevel(root)
        win.title("Export tables and sequences")
        win.transient(root)
        frm = ttk.Frame(win, padding=10)
        frm.pack(fill="both", expand=True)
        files = [("genes", "Gene table (.tsv): genes, element of each, coordinates, product"),
                 ("families", "Comparative tables (.tsv): gene families in each genome, shared counts"),
                 ("blast", "BLAST hits drawn as bands (.tsv)"),
                 ("faa", "Proteins (.faa)"), ("fna", "CDS nucleotides (.fna)")]
        pick = {k: tk.BooleanVar(value=True) for k, _ in files}
        fam_id, fam_cov = tk.IntVar(value=30), tk.IntVar(value=50)
        ttk.Label(frm, text="Files", font=("", 10, "bold")).pack(anchor="w")
        for k, t in files:
            cb = ttk.Checkbutton(frm, text=t, variable=pick[k])
            cb.pack(anchor="w")
            if k == "blast" and c["compare"] == "none" or k == "families" and not blast_exe("blastp"):
                pick[k].set(False)
                cb.state(["disabled"])
            if k == "families":       # thresholds for the blastp families, under their checkbox
                fam = ttk.Frame(frm)
                fam.pack(anchor="w", padx=(22, 0), pady=(0, 2))
                for text, v in [("blastp identity min.", fam_id), ("%   coverage of both proteins min.", fam_cov)]:
                    ttk.Label(fam, text=text, foreground="#555").pack(side="left", padx=(0, 3))
                    ttk.Spinbox(fam, from_=0, to=100, increment=5, textvariable=v, width=4).pack(side="left")
                ttk.Label(fam, text="%", foreground="#555").pack(side="left", padx=(3, 0))
        ttk.Label(frm, text="Genes", font=("", 10, "bold")).pack(anchor="w", pady=(8, 0))
        scope = tk.StringVar(value="all")
        for v, t in [("all", "All genes drawn"), ("elements", "Only genes inside mobile elements"),
                     ("highlighted", "Only highlighted genes")]:
            ttk.Radiobutton(frm, text=t, value=v, variable=scope).pack(anchor="w")
        ttk.Label(frm, text="Files are named <name>_genes.tsv, <name>_families.tsv, <name>_shared.tsv,\n"
                            "<name>_blast.tsv, <name>_cds.faa and <name>_cds.fna. "
                            "Coordinates are 1-based on the original contig.",
                  foreground="#777", font=("", 8), justify="left").pack(anchor="w", pady=(8, 0))

        def go():
            what = [k for k, _ in files if pick[k].get()]
            if not what:
                return
            start = os.path.splitext(c["output"])[0]
            prefix = filedialog.asksaveasfilename(parent=win, title="Export as (name without extension)",
                                                  initialdir=os.path.dirname(start),
                                                  initialfile=os.path.basename(start))
            if not prefix:
                return
            prefix = os.path.splitext(prefix)[0] if prefix.endswith((".tsv", ".faa", ".fna")) else prefix
            sc = scope.get()
            try:
                c.update(family_identity=float(fam_id.get()), family_coverage=float(fam_cov.get()))
            except (tk.TclError, ValueError):
                messagebox.showerror(APP, "Family identity and coverage must be numbers.", parent=win)
                return
            win.destroy()
            run(lambda log: export(c, prefix, sc, what, log),
                lambda paths: status.set("Exported: " + ", ".join(os.path.basename(p) for p in paths)))

        bb = ttk.Frame(frm)
        bb.pack(fill="x", pady=(10, 0))
        ttk.Button(bb, text="Export...", command=go).pack(side="right")
        ttk.Button(bb, text="Cancel", command=win.destroy).pack(side="right", padx=4)

    for t, fn in [("Preview", preview), ("Save figure", save)]:
        ttk.Button(actions, text=t, command=fn).pack(side="left", padx=2, ipady=4, expand=True, fill="x")
    extra = ttk.Frame(left)
    extra.pack(fill="x", pady=(4, 0))
    ttk.Button(extra, text="Open project...", command=open_project).pack(side="left", padx=2)
    ttk.Button(extra, text="Show command", command=show_command).pack(side="left", padx=2)
    ttk.Button(extra, text="Export...", command=export_dialog).pack(side="left", padx=2)

    for g in genomes:
        try:
            g["_cds"], g["_cds_of"] = count_cds(g["file"], g.get("record")), g.get("record")
        except Exception:
            g["_cds"], g["_cds_of"] = "?", g.get("record")
    refresh()
    apply_tree_order()        # a project opened with a Newick tree starts in its order
    root.mainloop()
