# Examples

Small public datasets to practise MobiSkua, each with the figure it should produce
(`*_example.png`) and its project file (`*_example.mobiskua.json`). Open a project in the window
with **Open project...** to see every option already set, or redraw it from the command line:

```bash
mobiskua --project examples/genomes/lambdoid_phages/lambdoid_example.mobiskua.json -o test.png
```

All sequences and annotations come from NCBI (public domain). Homology bands need BLAST+; without
it, choose *No comparison* (`--compare none`).

| Folder | What it practises |
|---|---|
| `genomes/lambdoid_phages` | comparing whole genomes: homology bands, aligning on a gene, highlighting, a tree in panel A |
| `mobile_elements/corynebacterium_prophages` | prophages from a table, host flanks, multi-contig files, renamed contigs |
| `mobile_elements/ecoli_IS` | elements annotated in GenBank, nested elements (IS inside prophages) |

## 1. Whole genomes: lambdoid phages

`genomes/lambdoid_phages/` holds phage lambda (NC_001416), HK022 (NC_002166) and HK97
(NC_002167), three temperate phages of *E. coli* with the same genome layout but a mosaic of shared
and swapped modules.

**Window**

1. **Add...** the three `.gbk` files.
2. In **Figure**: genes to highlight `integrase`, align on gene `integrase`, palette `sakura`.
3. **Preview**. Zoom with Ctrl + wheel on the head and tail genes, which are shared, and on the
   region right of the integrase, which differs between the phages.

**Command line**

```bash
cd examples/genomes/lambdoid_phages
mobiskua lambda_NC_001416.gbk HK022_NC_002166.gbk HK97_NC_002167.gbk \
    --name 1:lambda --name 2:HK022 --name 3:HK97 \
    --highlight integrase --align integrase --palette sakura -o lambdoid.png
```

Try next: `--reverse 2`, `--compare blastn` (DNA instead of protein), `--labels all`, or
`--palette okabe-ito`.

### A tree beside the figure (panel A)

The rows follow the leaves of a tree. Two ways, both with these three phages:

```bash
# no tree at hand: a dendrogram on the gene families the phages share (needs blastp)
mobiskua lambda_NC_001416.gbk HK022_NC_002166.gbk HK97_NC_002167.gbk \
    --name 1:lambda --name 2:HK022 --name 3:HK97 --tree genes -o lambdoid_tree.png

# a Newick file, as IQ-TREE, RAxML or FastTree write it
mobiskua lambda_NC_001416.gbk HK022_NC_002166.gbk HK97_NC_002167.gbk \
    --name 1:lambda --name 2:HK022 --name 3:HK97 --tree lambdoid.nwk -o lambdoid_tree.png
```

`lambdoid.nwk` is the gene-content dendrogram above, saved as Newick so that the file path can be
practised without running a phylogenetics program; it is a distance tree on shared genes, not a
published phylogeny. Its leaves are the file names, which is one of the names MobiSkua matches: the
rows are called lambda, HK022 and HK97 here and are still found.

In the window, the **Tree** tab has the same three choices (**Newick file...**, **Gene content**,
**None**). The genome list reorders itself to a Newick file as soon as you choose it.

Things to try:

- `--ladderize`, which puts the smaller clades on top, and `--tree-width-mm 45`.
- Rename the leaves of a copy of `lambdoid.nwk` to names MobiSkua cannot know
  (`((otherA,otherB),otherC);`). It says how many leaves matched and what they are called, and
  draws the figure without the tree rather than failing. Renaming the *rows* does not break the
  match: a row is still found by its record id and its file name.
- Delete the branch lengths from `lambdoid.nwk` (`((HK97_NC_002167,HK022_NC_002166),lambda_NC_001416);`).
  It is then drawn as a cladogram, with the leaves aligned and no scale bar.

## 2. Prophages from a table: *Corynebacterium macginleyi*

`mobile_elements/corynebacterium_prophages/` holds three contigs of *C. macginleyi*
GCF_016628435.1 (NCBI PGAP annotation) in **one** file, and the prophages found in them:

| File | Content |
|---|---|
| `cmacginleyi_contigs.gbff` | the three contigs, one GenBank record each |
| `prophages.tsv` | a table of your own: `contig`, `start`, `end`, `kind`, `label` |
| `genomad_provirus.tsv` | the same prophages as reported by geNomad, which ran on contigs named `GCF_016628435_3`, `_40`, `_50` |
| `assembly_for_genomad.fna` | the FASTA geNomad ran on, with those names |

**Window**

1. **Add...** `cmacginleyi_contigs.gbff`. It holds three contigs. Leave the answer empty so that
   MobiSkua draws the contigs carrying elements.
2. In **Mobile elements**: **Load table...** and choose `prophages.tsv`. The single row becomes
   three, one per prophage.
3. Host flank (kb): `5`. In **Figure**, highlight `integrase`. **Preview**.
4. Solid lines mark prophage boundaries. The dotted line on the second contig marks the contig end,
   where the prophage may continue.

**Renamed contigs.** **Remove all** elements and **Load table...** `genomad_provirus.tsv`. Its
contig names do not match the GenBank file, so MobiSkua offers to match them by sequence. Choose
`assembly_for_genomad.fna`. Annotators such as Bakta and DFAST rename contigs in the same way.

**Command line**

```bash
cd examples/mobile_elements/corynebacterium_prophages
mobiskua cmacginleyi_contigs.gbff --table prophages.tsv --flank-kb 5 \
    --highlight integrase --palette okabe-ito -o prophages.png
mobiskua cmacginleyi_contigs.gbff --table genomad_provirus.tsv \
    --assembly assembly_for_genomad.fna --flank-kb 5 -o prophages_genomad.png
```

## 3. Annotated elements: insertion sequences in *E. coli* K-12

`mobile_elements/ecoli_IS/` holds three regions of *E. coli* K-12 MG1655 (NC_000913.3), each around
a cryptic prophage (CP4-6, DLP12, Qin). NCBI annotates the insertion sequences as
`mobile_element` features and the prophages as `misc_feature`s, so no table is needed.

**Window**

1. **Add...** the three `.gbk` files.
2. In **Mobile elements**: **From GenBank**. Fourteen elements appear in the list.
3. Highlight `transposase`, then **Preview**.

Look for:

- IS5A in CP4-6 and IS5B in DLP12, joined by a ~100% identity band: the same insertion sequence
  copied into two prophages.
- *IS911A/IS30A/IS911A-1*: an IS911 interrupted by an IS30 that inserted into it. Elements nested
  inside the prophage are drawn with thinner boundary lines.

**Add an element by hand.** Select the Qin row, **Add by hand...**, start `11000`, end `12500`,
kind `transposon`, label `test`. Coordinates refer to the sequence in the file, here 1 to 27001.

**Command line**

```bash
cd examples/mobile_elements/ecoli_IS
mobiskua ecoli_CP4-6.gbk ecoli_DLP12.gbk ecoli_Qin.gbk --gbk-elements \
    --highlight transposase --name 1:CP4-6 --name 2:DLP12 --name 3:Qin -o ecoli_IS.png
```

## Your own data

A table for **Load table...** (`--table`) needs only a header and three columns. `kind` (provirus,
virus, plasmid, IS, transposon, integron or element) and `label` are optional:

```
contig	start	end	kind	label
contig_12	10500	52300	provirus	phiA
contig_12	60110	61400	IS	IS3-like
```

Coordinates are 1-based and refer to the whole contig. BED files (0-based starts) are read as well.
