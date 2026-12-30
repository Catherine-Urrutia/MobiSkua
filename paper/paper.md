---
title: 'MobiSkua: synteny figures of mobile genetic elements'
tags:
  - Python
  - bioinformatics
  - mobile genetic elements
  - bacteriophages
  - prophages
  - plasmids
  - comparative genomics
  - synteny
authors:
  - name: Catherine Urrutia
    orcid: 0000-0002-0206-5209
    affiliation: 1
affiliations:
  - name: Programa de Doctorado en Ciencias Mención Biología Celular y Molecular Aplicada, Universidad de La Frontera, Temuco 4811230, Chile
    index: 1
date: 15 December 2026  # TODO: date of submission
bibliography: paper.bib
---

<!--
DRAFT. Not to be submitted before the requirements in the TODO notes are met:
the repository must have been public, with active development, for more than six months,
and there must be evidence of research use. Aim for 750-1000 words.
-->

# Summary

Mobile genetic elements (MGEs), such as prophages, plasmids, insertion sequences, transposons and
integrons, move genes within and between bacterial genomes. Comparing them usually means looking
at their gene order (synteny) next to that of related elements and their insertion sites.
MobiSkua is a Python program that draws such comparisons as publication-ready figures. Genomes
are drawn as rows of gene arrows coloured by functional category, using PHROG categories for
phages [@Terzian2021] or categories inferred from gene products otherwise, and neighbouring rows
are joined by homology bands computed with BLAST+ [@Camacho2009]. Genes of interest, such as
auxiliary metabolic genes, are highlighted.

MobiSkua reads the GenBank output of common annotators (Prokka, Bakta, NCBI PGAP, DFAST,
RAST and Pharokka) and places MGEs on their host contigs from the tables of the detectors that
predicted them: geNomad [@Camargo2024], CheckV [@Nayfach2021], ISEScan [@Xie2017],
IntegronFinder 2 [@Neron2022] and MOB-suite [@Robertson2018]. It can also find a known element
itself by blastn. Each element is drawn over its host contig, with its boundaries, nested
elements and a chosen length of flanking host sequence. MobiSkua has both a window, for
interactive exploration, and a command line, for reproducible figures. Every saved figure keeps
all of its options in a project file from which it can be redrawn. Alongside the figure,
MobiSkua exports the data behind it: gene tables, families of homologous genes, BLAST hits and
CDS sequences.

# Statement of need

General-purpose synteny tools such as Easyfig [@Sullivan2011], genoPlotR [@Guy2010] and clinker
[@Gilchrist2021] draw gene-order comparisons from annotated sequences, but they leave the
user to locate the MGEs and to cut out the regions to compare. For MGEs this is the
time-consuming step: detectors report element coordinates in their own table formats, often on
contig names that the annotator has since renamed, and an element must be shown with enough
host sequence to see where it inserted. MobiSkua connects these steps. It reads detector tables
directly, matches renamed contigs by sequence, crops each contig to its elements and their
flanks, and marks where an element may continue past a contig end. The figure, the
data tables and the project file come from one run.

MobiSkua is intended for microbiologists and phage biologists who compare prophages, plasmids
or other MGEs across isolates or metagenome-assembled genomes. A Windows application that
bundles BLAST+ makes it usable without the command line.

<!-- TODO: say how MobiSkua differs from tools you have tried, from your own experience. -->

# Research use

<!--
TODO (required by JOSS): describe real research in which MobiSkua has been used, at least by you,
with references (thesis, poster, preprint, article). Aspirational future use does not count.
-->

# Figure

<!--
TODO: add a figure, for example one of the examples (lambdoid phages or E. coli IS inside
prophages), copied into this folder:
![Caption.](figure.png)
-->

# AI usage disclosure

<!--
TODO: complete and check this section; JOSS requires it to be accurate and complete.
-->

Parts of the code, tests and documentation of MobiSkua, and an initial draft of this paper,
were written with the assistance of Anthropic's Claude (Claude Code, Claude Opus 5.5 model).
It was used for TODO (for example, code generation, refactoring, test scaffolding, documentation
and manuscript drafting). The author defined the problem, made the design decisions, and reviewed,
modified and validated all AI-generated code and text, including by testing on real annotator
and detector output.

# Acknowledgements

We thank Miguel Urrutia for designing the MobiSkua logo. TODO: funding sources, or state that
there was no specific funding.

# Conflicts of interest

The author declares no conflicts of interest.  <!-- TODO: confirm -->

# References
