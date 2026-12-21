# Alnscape

**Publication-quality multiple sequence alignment figures, in a single HTML file. No install, no server, no upload.**

Open `index.html` in a browser, drop in an aligned FASTA / Clustal / Stockholm file, and get a clean, soft-coloured MSA figure with conservation tracks, a phylogenetic tree, structure annotations and one-click SVG / PNG export. Inspired by ESPript, with a modern look and an interactive interface.

> **Status: beta (v0.1).** The browser viewer is feature-complete and tested. A Colab notebook version is planned (see [Roadmap](#roadmap)). Bug reports and feature requests are welcome.

<p align="center"><img src="docs/img/msa-with-tree.png" alt="MSA with phylogenetic tree" width="900"></p>

## Features

**Alignment figure**
- Reads **aligned** FASTA, Clustal (`.aln`) and Stockholm files; protein or DNA/RNA
- Colour modes: conservation (identical / similar), per-residue chemistry, identity to reference, conservation gradient
- Palettes: Deep soft, Pastel, Vivid, Ocean, Mono (print); custom colours; **light and dark figure themes**; soft, plain or **fully transparent** background
- Tracks: conservation curve and class band, conservation bars, sequence logo, hydrophobicity (Kyte–Doolittle), net charge, gap fraction, structure burial
- Consensus row, per-group consensus rows, `% identity to reference` column, optional **Clustal-style `* : .` symbol row**
- Conservation rule: identity / BLOSUM62 threshold, or Clustal strong/weak groups; optional **strict mode** where any gap breaks conservation

**Analysis**
- Sequence groups (by name pattern) with group-specific column detection
- Column filters: conserved, variable, different from reference, group-specific, gap-limited, context windows
- Motif search with regular expressions or PROSITE patterns, highlighted on the alignment
- Variant calling against a reference (substitution / insertion / deletion), CSV export
- Click any residue or column for position-level details (counts, conservation, per-group composition)
- Statistics scope: whole file, shown sequences, or one group

**Annotation and structure**
- Secondary structure (typed ranges, DSSP string, or from a PDB file), domain and motif bands, marked positions
- Load a **PDB** file: maps a chain onto the reference, derives secondary structure (HELIX/SHEET records or Cα geometry), ligand-contact residues and burial

**Phylogenetic tree**
- Neighbour-joining or UPGMA; p-distance, Poisson or Jukes–Cantor correction; midpoint or reference-outgroup rooting
- Bootstrap support, Newick import and export
- Rectangular or circular layout, tree-only view, or **MSA + tree** side by side
- Export the MSA only, the tree only, or both

**Export**
- SVG (text kept as text, so it stays editable in Illustrator / Inkscape / Affinity), PNG at any dpi, figure width in mm
- Column table and variant table as CSV, tree as Newick, all settings as a JSON file you can reload

## Quick start

1. Download `index.html` (or clone this repo).
2. Open it in a modern browser. It has been tested in Chrome / Chromium; Edge, Firefox and Safari should work but are less tested.
3. Click **Load demo**, or upload your own alignment.

Or host it: enable GitHub Pages (Settings → Pages → deploy from `main`, root) and share the link.

## Privacy

Everything runs locally in your browser. The page makes **no network requests** and your sequences never leave your computer. It works offline.

## Large alignments

| | Limit |
|---|---|
| Sequences per file | 5,000 |
| Sequences drawn in the MSA views | 100 at a time (more on request, slower) |
| Tree | 2,000 sequences (confirmation above 1,000); larger trees can be imported as Newick |

For files with more than 100 sequences:
- The **Overview** tab shows every sequence and column as one compact image.
- The MSA and MSA + Tree views show the first 100 sequences (you choose which under *Sequences*).
- Conservation, sequence logo, consensus and the other statistics are calculated on the **whole file** (or whichever scope you choose under *Statistics computed from*). The figure header states which, so a figure cannot be misread.
- The Tree tab builds a tree from all sequences by default; names are hidden above 100 leaves.

Timings (modern laptop, browser-based neighbour-joining): about 10 s for 1,000 sequences, about 20 s for 2,000, over a minute for 3,000. For very large sets, build the tree with FastTree or IQ-TREE and import the Newick.

## Input notes

- The sequences must already be **aligned** (all rows the same width, gaps as `-`). The viewer does not align sequences. Use MAFFT, Clustal Omega, MUSCLE or similar first.
- Groups: one per line, `Name: pattern1, pattern2 #hex`; patterns match sequence names as text or `/regex/`.
- Structure annotation uses **reference** residue numbering (the reference is selectable).

Example data in `examples/` is synthetic and made up for the demo (`demo.fasta`: a 12-sequence family; `demo_structure.pdb`: a small test structure matching the first sequence).

## How conservation is calculated

For each column, over the sequences in the chosen statistics scope:
- **Identity** is the count of the most common residue divided by the number of non-gap residues.
- **Similarity** is the mean pairwise BLOSUM62 score over all pairs of non-gap residues.
- **Information** is Shannon information in bits (sequence logo).
- A column needs at least two residues and at least the chosen non-gap fraction (default 50%). **Strict mode** requires no gaps at all, matching the Clustal `*` convention.
- **Clustal-style mode** uses the Clustal strong (`:`) and weak (`.`) residue groups.

## Building from source

The single-file viewer is assembled from the parts in `src/`:

```bash
python build.py     # writes index.html; standard library only
```

`src/` holds the CSS, HTML and five JavaScript modules (parsing and statistics, tree engine, helpers and themes, figure rendering, user interface). There are no dependencies and no build tooling.

## Roadmap

- [ ] Google Colab notebook with the same features and a GUI
- [ ] FastTree / IQ-TREE integration in the notebook for large trees
- [ ] PDF export

## Contributing

Issues and pull requests are welcome. For bug reports please include a small alignment that reproduces the problem and the browser you use.

## References

- Henikoff & Henikoff (1992) BLOSUM62 substitution matrix. *PNAS* 89:10915
- Kyte & Doolittle (1982) hydropathy scale. *J Mol Biol* 157:105
- Saitou & Nei (1987) neighbour-joining. *Mol Biol Evol* 4:406
- Clustal residue similarity groups as used in the Clustal family of programs
- Robert & Gouet (2014) ESPript/ENDscript, the inspiration for this project. *Nucleic Acids Res* 42:W320

Not affiliated with ESPript, Clustal or their authors.

## License

MIT, see [LICENSE](LICENSE).
