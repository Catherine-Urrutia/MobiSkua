# MobiSkua

<img src="https://raw.githubusercontent.com/Catherine-Urrutia/MobiSkua/main/logo3.jpg" alt="MobiSkua" width="180">

Synteny figures of mobile genetic elements (MGEs).

MobiSkua draws genomes as rows of gene arrows coloured by functional category (PHROG for phages),
joins neighbouring rows with tblastx or blastn homology bands, and highlights genes of interest such
as auxiliary metabolic genes (AMGs). It has a window for interactive use and a command line for
reproducible figures. Every saved figure keeps its options in a `.mobiskua.json` project file.

> **Status:** early development (0.1.0). It reads GenBank files and element coordinates
> from geNomad, CheckV, ISEScan, IntegronFinder, MOB-suite and GenBank annotations, and finds known
> elements itself with blastn. The rest of the roadmap is not implemented yet.

## Installation

### Windows: ready-to-run app

Download `MobiSkua-windows-x64.zip` from the [Releases](https://github.com/Catherine-Urrutia/MobiSkua/releases) page, unzip it and open
`MobiSkua.exe`. It includes BLAST+ and the examples, so nothing else is needed. The app is not
signed, so the first time Windows may say "Windows protected your PC": click **More info** and then
**Run anyway**.

### With Python (Windows, Linux, macOS)

```bash
pip install mobiskua     # or, from a clone of this repository: pip install .
mobiskua --version
mobiskua-gui             # the window (on Windows, without a console)
```

Requirements: Python ≥ 3.9, Biopython, Matplotlib and Pillow. Homology bands and gene families
need [BLAST+](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html)
(`tblastx`, `blastn`, `blastp`, `makeblastdb`) on the `PATH`, or in a folder named by the
`MOBISKUA_BLAST` environment variable:

- Ubuntu/Debian: `sudo apt install ncbi-blast+`
- macOS: `brew install blast`
- conda (Linux, macOS): `conda install -c bioconda blast`
- Windows: the `ncbi-blast-*-win64.exe` installer from
  [NCBI](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/), which adds BLAST+ to the
  `PATH`

Without BLAST+ MobiSkua still draws, but without homology bands, and it warns you.

## Usage

New to MobiSkua? [`examples/`](https://github.com/Catherine-Urrutia/MobiSkua/blob/main/examples/README.md) has three small public datasets with
step-by-step exercises for the window and the command line.

Open the window:

```bash
mobiskua
```

In the preview, **double-click a genome** to reverse it (double-click again to undo). The row
under the pointer is outlined, and the figure is redrawn at once.

Add GenBank files, then use the **Mobile elements** tab:

- **Load table...** reads detector tables (geNomad, CheckV, ISEScan, IntegronFinder, MOB-suite) or a table of your own and places each element on its row. A
  multi-contig file becomes one row per contig carrying an element. If the annotator renamed the
  contigs, MobiSkua asks for the FASTA the detector ran on and matches contigs by sequence.
- **Find by sequence...** builds the table here: give it a FASTA of reference sequences (a
  transposon, an insertion sequence, a plasmid) and it blasts them against the contigs with blastn,
  keeping every hit as an element. No script needed, and the same search runs from the command line
  with `--find`.
- **From GenBank** reads the elements annotated in the files (`mobile_element`, prophage
  `misc_feature`).
- **Add by hand...** adds an element to the selected row, with its kind and an optional label.
- **Save table...** writes the whole list as a `.tsv` that **Load table...** and `--table` read back,
  so a search or a set of hand-typed elements can be reused and edited.
- **Host flank (kb)** crops each row to its elements plus this much host sequence;
  **Host genes** draws the genes outside the elements in grey or in their colour.

Command line:

```bash
mobiskua prophage.gbk free_virus.gbk relative.gbk -o figure.svg \
    --highlight cysH,phoD --align cysH --reverse 3 \
    --group "1-3:Shared lineage" --species "1:Poa annua"
```

### GenBank files from any annotator

MobiSkua reads the GenBank output of Prokka, Bakta, NCBI PGAP, DFAST, RAST/RASTtk and
Pharokka/Phold, plain or gzipped (`.gbk`, `.gbf`, `.gbff`, `.gb`, `.gbff.gz`). A file may hold a
whole assembly, one record per contig:

```bash
mobiskua assembly.gbff --record 1:contig_3          # one contig of a multi-contig file
mobiskua assembly.gbff --genomad provirus.tsv      # one row per contig carrying an element
```

| Annotator | What MobiSkua takes into account |
|---|---|
| Pharokka / Phold | PHROG category in `/note` or `/function`, used for colours |
| Prokka | long contig names glued to the length in the LOCUS line (`NODE_3_..._cov_23.418188106 bp`), which Biopython rejects, are repaired on reading |
| Prokka, Bakta, DFAST, PGAP | categories guessed from `/product`, including transposases, conjugation and plasmid replication genes |
| RAST / RASTtk | no `/locus_tag`: the `RAST2:`/`SEED:` feature id is used instead; `genbank_merged` files (all contigs in one record, marked by `fasta_record`) are mapped back to their contigs |
| NCBI (PGAP or curated) | `mobile_element` features and prophage `misc_feature`s with `--gbk-elements` |

Bakta (`contig_1`, `contig_2`…) and DFAST (`sequence1`, `sequence2`…) rename contigs by
default, so the names in detector tables no longer match. Give the FASTA the detector ran
on with `--assembly`. MobiSkua then pairs contigs by identical sequence. Alternatively, keep the
original names when annotating (`bakta --keep-contig-headers`, `dfast --use_original_name t`).
Prokka and PGAP keep them.

Tested on real output of Bakta 1.11, Prokka 1.15.6, DFAST 1.5.3 and NCBI PGAP 6.10. The RAST
layout follows its exporter (`rast_export_genome`) and is covered by tests.

### Mobile genetic elements

MobiSkua shades each element over its host contig. A solid line marks a boundary. A dotted line
marks a contig end or a crop, where the element may continue. Host genes outside the elements are
drawn in grey.

```bash
# prophages predicted by geNomad, each with 5 kb of host sequence on both sides
mobiskua contig_3.gbk contig_40.gbk --flank-kb 5 --highlight integrase \
    --genomad out/sample_find_proviruses/sample_provirus.tsv

# insertion sequences predicted by ISEScan (isescan.py --seqfile assembly.fna --output is_out)
mobiskua assembly.gbff --isescan is_out/assembly.fna.tsv --flank-kb 2 --highlight transposase

# plasmid contigs and their IS reconstructed by MOB-suite (mob_recon -i assembly.fna -o mob_out)
mobiskua assembly.gbff --mob-recon mob_out/contig_report.txt --mob-recon mob_out/mge.report.txt

# integrons found by IntegronFinder (integron_finder --local-max --gbk assembly.fna)
mobiskua assembly.gbff --integronfinder Results_Integron_Finder_assembly/assembly.integrons \
    --highlight intI1,dfrA1,aadA1,sul1

# a transposon and an insertion sequence looked for by MobiSkua itself, and the table kept
mobiskua 27P.gbff 71E.gbff --find tn7.fa --find is10r.fa --find-length 300 \
    --save-table elements.tsv

# insertion sequences and cryptic prophages already annotated in an NCBI record
mobiskua NC_000913.gbk NC_000913.gbk --gbk-elements \
    --region 1:260000-300000 --region 2:562000-589000 --name 1:CP4-6 --name 2:DLP12
```

| Option | Meaning |
|---|---|
| `--genomad TSV` | `*_provirus.tsv`, `*_virus_summary.tsv` or `*_plasmid_summary.tsv` |
| `--checkv TSV` | `contamination.tsv`: viral regions of proviruses |
| `--isescan TSV` | ISEScan per-genome table (`<genome>.fna.tsv` or `.csv`): insertion sequences labelled by family, partial copies marked |
| `--integronfinder INTEGRONS` | IntegronFinder 2 `<replicon>.integrons`: the rows of each integron (integrase, promoters, attC sites and cassettes) become one element, from its first base to its last, labelled `complete`, `In0` (integrase without cassettes) or `CALIN` (cassettes without integrase) |
| `--mob-recon TXT` | MOB-suite `mob_recon` output: `contig_report.txt` (plasmid contigs, labelled by MOB-cluster and replicon type) or `mge.report.txt` (IS and transposons found by BLAST on the contigs) |
| `--table FILE` | any of the tables above (recognised by its header), a table of your own with `contig`, `start`, `end` and optional `kind`, `label` and `genome`, or a BED file. `genome` (the file name, e.g. `27P` for `27P.gbff`) keeps apart assemblies whose contigs share names (`contig_1`, `contig_2`…) |
| `--gbk-elements` | `mobile_element` features of the GenBank files (IS, transposons, integrons) and `misc_feature`s whose note names a prophage |
| `--find FASTA` | reference sequences to look for in the rows with blastn: every hit becomes an element (see below) |
| `--find-kind KIND` | the kind of every element found with `--find`, whatever its FASTA description says |
| `--find-identity`, `--find-length` | least identity (%, default 80) and least length (bp, default 500) of a hit |
| `--save-table FILE` | write the elements placed on the rows as a table `--table` reads back |
| `--assembly FASTA` | the assembly the detector ran on, to match contigs the annotator renamed |
| `--element row:start-end[:kind[:label]]` | an element typed by hand; kind is `provirus`, `virus`, `plasmid`, `IS`, `transposon`, `integron` or `element` |
| `--flank-kb` | crop each row to its elements plus this much host sequence |
| `--host-genes` | `grey` (default) or `colour` |

#### Finding a known element yourself

A detector surveys a genome for everything of its kind. `--find` (**Find by sequence...** in the
window) does the opposite: it looks for the sequences you give it, which is what you want when you
already know the element and no detector covers it. Each FASTA record is blasted against the
contigs of every row, and each hit becomes an element:

- the **label** is the FASTA id, so name the records after the element (`>Tn7`, not `>contig_2`);
- the **kind** is the one the description names (`>Tn7 transposon`, `>IS10R insertion sequence`),
  or `--find-kind` for all of them;
- a hit covering less than 95% of the reference is labelled with the part that was found, e.g.
  `Tn7 (8219-14067)`, which is how a transposon interrupted by an insertion reads;
- hits nested in a longer hit of the same reference on the same contig are dropped, and each
  element remembers which file it came from, so assemblies whose contigs share names do not mix.

`--find-length` is the filter that matters. A 14 kb transposon broken in two needs a low value to
keep both pieces; an insertion sequence needs a high one to keep only whole copies. One run has one
threshold, so to use two, run MobiSkua twice with `--save-table` and load both tables.

Elements are matched to rows by record id (with or without version), locus name or file name. The
same element read from two tables is drawn once. Abutting elements of one kind share a label, so
an IS interrupted by another reads as `IS911A/IS30A/IS911A-1`.

Genes from NCBI PGAP, Prokka or Bakta have no PHROG category. `--colour-by product` (also the
`auto` fallback) guesses one from words in `/product`, such as integrase, portal or holin.

### A tree beside the figure (panel A)

`--tree` draws a tree on the left (panel A) and puts the rows (panel B) in the order of its
leaves, so related genomes sit together:

```bash
mobiskua lambda.gbk HK022.gbk HK97.gbk --tree phages.treefile -o figure.svg   # IQ-TREE, RAxML, FastTree...
mobiskua lambda.gbk HK022.gbk HK97.gbk --tree genes -o figure.svg             # no tree at hand
```

- **A Newick file:** leaves are matched to rows by the name shown (`--name`), record id (with or
  without version), LOCUS name or file name. Case is ignored, and spaces and underscores count as
  the same. Leaves without a row are left out, and rows without a leaf go below the tree. Branch
  lengths give a scale bar, and support values (`95` or IQ-TREE's `80/95`) are written at the nodes.
  A tree without branch lengths is drawn as a cladogram.
- **`genes`:** a gene-content dendrogram, built by UPGMA on the share of homologous gene families
  between rows (1 − Jaccard; families as in the export below, by blastp). It groups genomes by the
  genes they share; it is not a phylogeny.
- `--ladderize` puts smaller clades on top; `--tree-width-mm` sets the width of panel A (default 30).

In the window, the **Tree** tab sets the same options. The genome list follows the tree's order.

### Exporting genes, BLAST hits and sequences

Besides the figure, MobiSkua can write the data behind it (**Export...** in the window, or
`--export` on the command line):

```bash
mobiskua contig_3.gbk contig_40.gbk --genomad provirus.tsv --flank-kb 5 -o figure.svg --export
# figure.svg, figure_genes.tsv, figure_families.tsv, figure_shared.tsv, figure_blast.tsv,
# figure_cds.faa, figure_cds.fna

mobiskua ... --export results/prophages --export-scope elements --export-only   # no figure
```

| File | Contents |
|---|---|
| `_genes.tsv` | one line per gene drawn: row, genome, contig, the element it lies in (the innermost one, so an IS inside a prophage wins) and its kind, locus_tag, gene, product, PHROG category, category from product, start, end, strand, length in bp and aa, `/amg`, highlighted, family |
| `_families.tsv` | comparative table: one line per family of homologous genes, with its name, category, the element kinds it occurs in, how many genomes carry it, whether all do (`core`), and one column per genome with its genes in the family |
| `_shared.tsv` | genome × genome matrix: number of families both carry (diagonal: families in each genome) |
| `_blast.tsv` | the hits drawn as bands: both rows, coordinates, the genes each side overlaps, strand (same or opposite), identity, alignment length, E-value and bitscore |
| `_cds.faa`, `_cds.fna` | proteins (the annotator's `/translation`, else translated with `/transl_table`, default 11) and CDS nucleotide sequences, with genome, element and location in each header |

Families come from an all-against-all blastp of the exported proteins (BLAST+ `blastp` and
`makeblastdb`). Two genes join a family when they share at least `--family-identity` % identity
(default 30) over at least `--family-coverage` % of both proteins (default 50); families are
joined through shared members (single linkage) and numbered F001, F002… in order of first
appearance. The gene table gives each gene's family, so it can be filtered or joined with the
comparative table.

Coordinates are 1-based on the original contig, also for cropped or reversed rows. BLAST hits
pass the same `--min-identity` and `--min-length` filters as the figure. `--export-scope`
exports `all` genes drawn (default), only those inside `elements`, or only `highlighted` ones.
Write `--export` after the GenBank files, or give it a prefix, so it does not take a file name.

Redraw a saved figure, optionally to another format:

```bash
mobiskua --project figure.mobiskua.json -o figure.pdf
```

Main options (`mobiskua --help` lists all of them):

| Option | Meaning |
|---|---|
| `--highlight` | genes to highlight, by name, product word or locus_tag |
| `--no-amg` | do not highlight genes carrying an `/amg` qualifier |
| `--align` | gene placed in the same column in every row |
| `--region row:start-end` | draw only part of a genome |
| `--reverse` | rows to reverse-complement |
| `--group rows:title`, `--species row:name` | group titles and italic species names |
| `--colour-by` | `auto`, `phrog` (PHROG category in `/note` or `/function`), `product` (category from `/product` words), `colour` (`/colour` qualifier) or `grey` |
| `--compare` | `tblastx` (default), `blastn` or `none`; filtered by `--min-identity` and `--min-length` |
| `--labels` | `highlighted`, `all` or `none` |
| `--palette` | `slate` (default), `okabe-ito` (colour-blind safe), `earth`, `sakura`, `purple` or `classic` |
| `--width-mm` | 89 for one journal column, 183 for two |

BLAST results are cached in `~/.cache/mobiskua` (Windows: `%LOCALAPPDATA%\mobiskua\cache`).

## Roadmap: a mobilome-focused tool

- Done: geNomad, CheckV, ISEScan, IntegronFinder, MOB-suite and GenBank-annotated elements, and the
  search for a known element by blastn, in the command line and the window; boundaries against host
  flanks with contig-edge flags; nested elements.
- Input from more MGE detectors: ICEfinder/CONJscan; GFF3 + FASTA besides GenBank.
- Integration sites: attL/attR direct repeats and tRNA genes at the insertion point.
- Functional modules by element type (phage, plasmid, IS/transposon, integron).
- Free versus integrated copies of the same element, with circular-permutation detection.
- Automatic highlighting of cargo genes (AMGs, antibiotic resistance, virulence, defence).
- Faster homology (MMseqs2/DIAMOND).

## Development

```bash
pip install -e ".[test]"
pytest
```

GitHub Actions runs the tests on Linux and Windows on every push (`.github/workflows/tests.yml`),
and also on macOS when the workflow is run by hand (**Actions > tests > Run workflow**).
Pushing a version tag (`git tag v0.1.0 && git push --tags`) builds the Windows app, checks it on
an example and attaches it to the release (`.github/workflows/windows-app.yml`). Publishing a GitHub
release uploads the package to PyPI (`.github/workflows/pypi.yml`).

## Citation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25815762.svg)](https://doi.org/10.5281/zenodo.25815762)

If you use MobiSkua, please cite it with the details in [CITATION.cff](https://github.com/Catherine-Urrutia/MobiSkua/blob/main/CITATION.cff) (on GitHub, the
**Cite this repository** button):

> Urrutia, C. (2026). *MobiSkua: synteny figures of mobile genetic elements*. Zenodo.
> <https://doi.org/10.5281/zenodo.25815762>

This DOI always leads to the latest version; each version also has its own DOI on Zenodo.

## Credits

MobiSkua is written by Catherine Urrutia. The logo is by **Miguel Urrutia**
(<sigilgrafico@gmail.com>, [portfolio](https://www.behance.net/gallery/260020053/Portafolio)), who
designed the wordmark and the skua mark (`logo3.jpg`).

## License

The code is MIT; see [LICENSE](https://github.com/Catherine-Urrutia/MobiSkua/blob/main/LICENSE). The logo is not covered by that licence: it belongs to its
author and is not to be reused or modified without his permission.
