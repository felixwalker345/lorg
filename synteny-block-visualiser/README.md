# Synteny Block Visualiser

Identifies and visualises conserved synteny blocks between two or more genome assemblies, revealing large-scale chromosomal rearrangements, inversions, and translocations that distinguish species. In de-extinction genomics, synteny analysis informs which genomic regions of a proxy species are architecturally equivalent to the target, guiding the placement of engineered loci and the interpretation of genome-wide edit burden calculations.

## Approach — Baseline & Novel Layer

**Baseline:** MCScanX (Wang et al. 2012) and JCVI (Tang et al.) perform synteny
block detection and visualisation between modern genomes. This tool does not
re-implement the chaining algorithm — it wraps MCScanX/JCVI for block detection.

**Novel layer:** Reframed as a *proxy-vs-target synteny tool*. The de-extinction-
specific addition is the interpretation layer: detected rearrangements are classified
not just as structural variants but as *edit-implying events* — inversions and
translocations that differ between proxy and reconstructed target genome are flagged
as requiring structural correction beyond the point-mutation edit burden. Output
feeds `proxy-species-edit-burden-calculator` with a structural-variant edit count
and `large-insert-tolerance-predictor` with cassette placement risk scores.

This tool consolidates the deleted stubs `conserved-synteny-detector` and
`genome-rearrangement-mapper` (both deleted in stage1d as empty stubs; no unique
logic was salvaged).

## Inputs

- Two or more genome assemblies in FASTA format
- Species name labels corresponding to each assembly
- Optional: pre-computed pairwise alignment in PAF or MAF format (skips internal alignment step)
- Parameters: minimum synteny block length (bp), minimum number of anchors per block, dot-plot or ribbon diagram mode selection

## Outputs

- A synteny block table in BED-pair format (CSV) listing matched intervals between each genome pair with orientation and block identity
- A dot-plot visualisation for pairwise genome comparisons (PNG/SVG)
- A ribbon/Circos-style diagram for multi-genome synteny overview (PNG/SVG)
- A rearrangement summary listing inversions, translocations, and duplications detected between each pair

## Method

Identifies orthologous anchors between assemblies using k-mer based seeding or by parsing a provided alignment file. Chains collinear anchors into synteny blocks using a dynamic-programming chaining algorithm, filtering by minimum length and anchor density. Detects inversions as antiparallel chains and translocations as inter-chromosomal chains. Renders dot-plots with coloured orientation indicators and ribbon diagrams using proportional chromosome representations. Block coordinates are reported in both assembly coordinate systems.

## Dependencies

- `biopython` — FASTA I/O and k-mer indexing
- `matplotlib` — dot-plot and ribbon diagram rendering
- `pandas` — synteny block table and rearrangement summary
- `numpy` — chaining algorithm and coordinate arithmetic
- `pysam` — PAF/MAF alignment file parsing

## Status

Fixed in this branch, each fault now covered by `tests/test_blocks.py`:

- **Identity was hardcoded to 1.0.** Every block was reported as a perfect match
  whatever its divergence. The column is now `seed_coverage`, the share of the
  block covered by matching k-mers, and 5% of bases changed gives 0.96 rather
  than 1.00.
- **Blocks bridged unrelated sequence.** With no limit on the gap between seeds, a
  10 kb insertion was absorbed into one 20 kb "collinear" block. A chain now ends
  when the gap in either genome exceeds 5 kb, and the insertion splits the region
  into two blocks.
- **Inversion coordinates were wrong at both ends.** The second genome's start and
  end were swapped and short by the k-mer length. An exact inversion of
  chr1:5000-10000 was reported as 5014-9986; it is now within 2 bp at each end.

Known limits, unchanged:

- Chromosomes are matched by name, so nothing is compared between differently
  named scaffolds.
- Exact k-mer seeding only: no spaced seeds, no alignment, no handling of repeats
  beyond the chain-score threshold.
- `seed_coverage` is coverage, not sequence identity; it falls as divergence rises
  but is not a percentage identity.
- Everything here is tested on simulated sequence only.
