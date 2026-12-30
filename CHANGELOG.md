# Changelog

All notable changes to MobiSkua are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[semantic versioning](https://semver.org/).

## [Unreleased]

## [0.1.0] - 2026-12-30

First public version.

### Added

- Synteny figures of genomes as rows of gene arrows, coloured by PHROG category, by category
  guessed from `/product`, by `/colour` qualifier or in grey, with six palettes (one colour-blind
  safe).
- Homology bands between neighbouring rows with tblastx or blastn, filtered by identity and length;
  BLAST results are cached.
- Highlighting of genes by name, product word or locus_tag, and of genes carrying an `/amg`
  qualifier; alignment of all rows on a chosen gene; regions, reversed rows, group titles and
  species names.
- GenBank input from Prokka, Bakta, NCBI PGAP, DFAST, RAST/RASTtk and Pharokka/Phold, plain or
  gzipped, including multi-contig files and repair of Prokka's malformed LOCUS lines.
- Mobile genetic elements read from geNomad, CheckV, ISEScan, IntegronFinder 2, MOB-suite
  (`mob_recon`), GenBank annotations (`mobile_element`, prophage `misc_feature`), BED files and
  tables of the user's own, or typed by hand; contigs renamed by the annotator are matched by
  sequence.
- `--find`: search for known elements (transposons, insertion sequences, plasmids) with blastn,
  and `--save-table` to keep the elements as a reusable table.
- Element drawing over the host contig, with boundaries, contig-end marks, nested elements and
  cropping to host flanks.
- A tree beside the figure (panel A), from a Newick file or from a gene-content dendrogram.
- Export of genes, homologous gene families, shared-family matrix, BLAST hits and CDS sequences.
- Project files (`.mobiskua.json`) that keep every option of a saved figure and redraw it.
- A window for interactive use and a command line for reproducible figures.
- Example datasets with step-by-step exercises, and tests run on Linux, Windows and macOS.

[Unreleased]: https://github.com/Catherine-Urrutia/MobiSkua/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/Catherine-Urrutia/MobiSkua/releases/tag/v0.1.0
