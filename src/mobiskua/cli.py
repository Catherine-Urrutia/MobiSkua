"""Command line. Without genomes it opens the window."""
import argparse, os

from . import __version__, search
from .config import DEFAULTS, load_project, new_genome, parse_region
from .elements import (KINDS, attach, parse_element, read_checkv, read_genomad, read_gbk_elements,
                       read_integronfinder, read_isescan, read_mob_recon, read_table,
                       rename_by_sequence, split_rows, write_table)
from .palettes import DEFAULT_PALETTE, PALETTES


def build_parser():
    p = argparse.ArgumentParser(prog="mobiskua",
                                description="Synteny figures of mobile genetic elements. "
                                            "Without arguments it opens the window. "
                                            "Rows are GenBank files from any annotator (Prokka, Bakta, "
                                            "PGAP, DFAST, RAST, Pharokka), plain or .gz; options taking "
                                            "ROW accept the row number or the file name without "
                                            "extension.")
    p.add_argument("gbk", nargs="*", help="GenBank files, in row order")
    p.add_argument("--record", action="append", default=[], metavar="ROW:ID",
                   help="contig to draw from a file holding several, e.g. 1:contig_3 "
                        "(default: the first, or every contig carrying an element)")
    p.add_argument("-o", "--output", default=DEFAULTS["output"], help="figure .svg/.pdf/.png")
    p.add_argument("--project", help="redraw a saved figure (.mobiskua.json)")
    p.add_argument("--gui", action="store_true", help="open the window with these files")
    p.add_argument("--reverse", default="", help="rows to reverse-complement: numbers or names, e.g. 3")
    p.add_argument("--region", action="append", default=[], help="row:start-end, e.g. 2:53834-84706")
    p.add_argument("--name", action="append", default=[], help="row:name shown in the figure")
    p.add_argument("--species", action="append", default=[], help="row:species (italics), e.g. 2:'Poa annua'")
    p.add_argument("--group", action="append", default=[],
                   help="rows:group title, e.g. 1-3:'Shared lineage'")
    p.add_argument("--between-groups", action="store_true", help="also compare rows of different groups")
    m = p.add_argument_group("mobile genetic elements")
    m.add_argument("--table", action="append", default=[], metavar="FILE",
                   help="element coordinates: a table with contig, start, end and optional kind "
                        "and label columns, a BED file, or a geNomad/CheckV/ISEScan/IntegronFinder/"
                        "MOB-suite table (recognised by its header)")
    m.add_argument("--genomad", action="append", default=[], metavar="TSV",
                   help="geNomad *_provirus.tsv, *_virus_summary.tsv or *_plasmid_summary.tsv; "
                        "elements are matched to rows by contig id")
    m.add_argument("--checkv", action="append", default=[], metavar="TSV",
                   help="CheckV contamination.tsv (viral regions of proviruses)")
    m.add_argument("--isescan", action="append", default=[], metavar="TSV",
                   help="ISEScan per-genome table (<genome>.fna.tsv or .csv): insertion sequences "
                        "labelled by family")
    m.add_argument("--integronfinder", action="append", default=[], metavar="INTEGRONS",
                   help="IntegronFinder 2 <replicon>.integrons table: each integron from its first "
                        "base to its last, labelled complete, In0 or CALIN")
    m.add_argument("--mob-recon", action="append", default=[], metavar="TXT",
                   help="MOB-suite mob_recon contig_report.txt (plasmid contigs) or mge.report.txt "
                        "(IS and transposons found on the contigs)")
    m.add_argument("--gbk-elements", action="store_true",
                   help="also draw the mobile_element features of the GenBank files "
                        "(insertion sequences, transposons, integrons)")
    m.add_argument("--element", action="append", default=[], metavar="ROW:START-END[:KIND[:LABEL]]",
                   help="element typed by hand, e.g. 2:7358-29312:provirus "
                        "(kind: provirus, virus, plasmid, IS, transposon, integron or element)")
    m.add_argument("--find", action="append", default=[], metavar="FASTA",
                   help="reference sequences (a transposon, an insertion sequence, a plasmid) to "
                        "look for in the rows with blastn: every hit becomes an element, labelled "
                        "with the FASTA id, and a partial hit says which part was found, e.g. "
                        "'Tn7 (8219-14067)'. The description may name the kind, as in "
                        "'>Tn7 transposon'")
    m.add_argument("--find-kind", default="", choices=["", *KINDS], metavar="KIND",
                   help="kind of every element found with --find, whatever its FASTA description "
                        f"says ({', '.join(KINDS)})")
    m.add_argument("--find-identity", type=float, default=search.IDENTITY, metavar="PERCENT",
                   help=f"--find: least identity of a hit (default {search.IDENTITY:g})")
    m.add_argument("--find-length", type=int, default=search.MIN_LENGTH, metavar="BP",
                   help=f"--find: least length of a hit (default {search.MIN_LENGTH}); lower it to "
                        "catch elements broken into short pieces")
    m.add_argument("--save-table", metavar="FILE",
                   help="write the elements placed on the rows as a table --table reads back, to "
                        "reuse or edit them by hand")
    m.add_argument("--assembly", action="append", default=[], metavar="FASTA",
                   help="the assembly detector ran on, to match contigs the annotator renamed "
                        "(Bakta, DFAST) by their sequence")
    m.add_argument("--flank-kb", type=float, default=None,
                   help="crop rows with elements to the elements ± this many kb of host sequence")
    m.add_argument("--host-genes", default="grey", choices=["grey", "colour"],
                   help="draw genes outside the elements in grey (default) or in their colour")
    p.add_argument("--highlight", default="", help="genes to highlight, e.g. cysH,phoH")
    p.add_argument("--no-amg", action="store_true", help="do not highlight /amg genes automatically")
    p.add_argument("--align", default="", help="gene placed in the same column in every row")
    p.add_argument("--colour-by", default="auto", choices=["auto", "phrog", "product", "colour", "grey"],
                   help="phrog: PHROG category in /note or /function; product: category guessed from "
                        "/product words (NCBI, Prokka or Bakta annotations); auto: the first available")
    p.add_argument("--compare", default="tblastx", choices=["tblastx", "blastn", "none"])
    p.add_argument("--min-identity", type=float, default=DEFAULTS["min_identity"])
    p.add_argument("--min-length", type=int, default=DEFAULTS["min_length"],
                   help="minimum hit length (aa for tblastx, bp for blastn)")
    p.add_argument("--labels", default="highlighted", choices=["highlighted", "all", "none"])
    p.add_argument("--palette", default=DEFAULT_PALETTE, choices=list(PALETTES))
    p.add_argument("--width-mm", type=float, default=DEFAULTS["width_mm"],
                   help="89 = one column, 183 = two columns")
    p.add_argument("--title", default="")
    t = p.add_argument_group("tree (panel A)")
    t.add_argument("--tree", default="", metavar="NEWICK|genes",
                   help="draw this Newick tree beside the rows and order the rows by its leaves (matched "
                        "by row name, record id or file name); 'genes' builds a gene-content dendrogram "
                        "(UPGMA on shared homologous gene families, needs blastp)")
    t.add_argument("--ladderize", action="store_true", help="ladderize the tree (smaller clades on top)")
    t.add_argument("--tree-width-mm", type=float, default=DEFAULTS["tree_width_mm"],
                   help="width of the tree panel (default 30)")
    e = p.add_argument_group("export (tables and sequences behind the figure)")
    e.add_argument("--export", nargs="?", const="", default=None, metavar="PREFIX",
                   help="write PREFIX_genes.tsv (genes with the element each lies in), PREFIX_families.tsv "
                        "and PREFIX_shared.tsv (homologous gene families per genome, by blastp), "
                        "PREFIX_blast.tsv (hits drawn as bands), PREFIX_cds.faa and PREFIX_cds.fna; without PREFIX, "
                        "next to the figure with its name")
    e.add_argument("--export-scope", default="all", choices=["all", "elements", "highlighted"],
                   help="genes to export: all drawn, only those inside elements, or only highlighted")
    e.add_argument("--export-only", action="store_true", help="export without drawing the figure")
    e.add_argument("--family-identity", type=float, default=30,
                   help="gene families: minimum blastp identity (%%) between two proteins (default 30)")
    e.add_argument("--family-coverage", type=float, default=50,
                   help="gene families: minimum part of both proteins the hit covers (%%, default 50)")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return p


def config_from_args(a):
    if a.project:
        cfg = load_project(a.project)
        if a.output != DEFAULTS["output"]:
            cfg["output"] = a.output
        return cfg
    cfg = dict(DEFAULTS)
    names = [os.path.splitext(os.path.basename(r))[0] for r in a.gbk]
    rev = {x.strip() for x in a.reverse.split(",") if x.strip()}
    cfg["genomes"] = [new_genome(os.path.abspath(r), reverse=str(i + 1) in rev or names[i] in rev)
                      for i, r in enumerate(a.gbk)]

    def row(text):
        k, v = text.split(":", 1)
        return (int(k) - 1 if k.isdigit() else names.index(k)), v

    for r in a.record:
        i, v = row(r)
        cfg["genomes"][i]["record"] = v
    for r in a.region:
        i, v = row(r)
        cfg["genomes"][i]["start"], cfg["genomes"][i]["end"] = parse_region(v)
    for r in a.name:
        i, v = row(r)
        cfg["genomes"][i]["name"] = v
    for r in a.species:
        i, v = row(r)
        cfg["genomes"][i]["species"] = v
    for r in a.group:
        rows, v = r.split(":", 1)
        first, _, last = rows.partition("-")
        for i in range(int(first) - 1, int(last or first)):
            cfg["genomes"][i]["group"] = v
    for r in a.element:
        i, v = row(r)
        el = parse_element(v)
        cfg["genomes"][i]["elements"].append({k: x for k, x in el.items() if k != "contig"})
    tables = ([read_table(t) for t in a.table] + [read_genomad(t) for t in a.genomad] +
              [read_checkv(t) for t in a.checkv] + [read_isescan(t) for t in a.isescan] +
              [read_integronfinder(t) for t in a.integronfinder] +
              [read_mob_recon(t) for t in a.mob_recon])
    if a.gbk_elements:
        tables += [read_gbk_elements(g["file"]) for g in cfg["genomes"]]
    if a.find:
        hits = search.find(a.find, [g["file"] for g in cfg["genomes"]], a.find_identity,
                           a.find_length, a.find_kind or None)
        print(f"blastn found {len(hits)} element(s) in the rows.")
        tables.append(hits)
    found = [el for t in tables for el in t]
    if a.assembly and found:
        n = rename_by_sequence(found, a.assembly, cfg["genomes"])
        print(f"Matched {n} element(s) to renamed contigs by sequence.")
    cfg["genomes"], multi = split_rows(cfg["genomes"], found)
    unplaced = attach(cfg["genomes"], found) if found else []
    for g in multi:
        print(f"Note: {os.path.basename(g['file'])} holds several contigs; drawing the first. "
              f"Choose one with --record ROW:ID.")
    if unplaced and cfg["genomes"]:
        print(f"Note: {len(unplaced)} element(s) lie on contigs not among the rows, e.g. "
              f"{unplaced[0]['contig']}. If the annotator renamed the contigs, add --assembly "
              f"with the FASTA the detector ran on.")
    cfg.update(output=a.output, highlight=a.highlight, highlight_amg=not a.no_amg, align=a.align,
               colour_by=a.colour_by, compare=a.compare, min_identity=a.min_identity,
               min_length=a.min_length, labels=a.labels, palette=a.palette, width_mm=a.width_mm,
               title=a.title, between_groups=a.between_groups, flank_kb=a.flank_kb,
               host_genes=a.host_genes, tree=a.tree if a.tree in ("", "genes") else os.path.abspath(a.tree),
               ladderize=a.ladderize, tree_width_mm=a.tree_width_mm)
    return cfg


def main(argv=None):
    a = build_parser().parse_args(argv)
    cfg = config_from_args(a)
    if a.save_table:
        n = write_table(a.save_table, cfg["genomes"])
        print(f"{n} element(s) written to {a.save_table}.")
    if a.gui or not cfg["genomes"]:
        from .gui import launch
        launch(cfg)
        return
    if cfg.get("tree") == "genes":
        cfg = dict(cfg, family_identity=a.family_identity, family_coverage=a.family_coverage)
    if not a.export_only:
        from .plot import save_figure
        save_figure(cfg)
    if a.export is not None or a.export_only:
        from .export import export
        cfg = dict(cfg, family_identity=a.family_identity, family_coverage=a.family_coverage)
        export(cfg, a.export or os.path.splitext(cfg["output"])[0], a.export_scope)


if __name__ == "__main__":
    main()
