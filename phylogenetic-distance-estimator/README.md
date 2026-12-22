# Phylogenetic Distance Estimator

Estimates evolutionary distance between a target extinct or endangered species and a set of candidate donor or proxy species. Useful for prioritising which extant species to use as a genomic reference or cell donor in de-extinction and conservation genomics workflows. Outputs a pairwise distance matrix and an optional phylogenetic tree, enabling researchers to rapidly rank species by genomic proximity without requiring a full-scale phylogenomic study.

## Inputs

- One or more multiple-sequence alignment files in FASTA or CLUSTAL format, covering shared orthologous gene regions or whole-genome alignments
- A plain-text list of species names corresponding to the sequences
- A substitution model selection parameter (e.g. `JC69`, `K2P`, `GTR+G`)
- Optional: a calibration file specifying node ages in Mya for time-scaled divergence estimation

## Outputs

- A pairwise distance matrix in CSV format
- A Newick-format phylogenetic tree file
- A matplotlib heatmap and dendrogram visualisation (PNG/SVG)
- A ranked species comparison table listing candidate donors ordered by proximity to the target

## Method

Performs multiple sequence alignment if unaligned input is provided, using a progressive alignment strategy. Computes pairwise substitution distances under the selected nucleotide or amino acid model. Constructs a distance-based tree using neighbour-joining. Optionally applies a molecular clock calibration to convert branch lengths to divergence times. Distance scores are normalised to a 0–1 scale for downstream ranking.

## Dependencies

- `biopython` — sequence I/O, alignment, and distance calculation
- `ete3` — tree construction, manipulation, and visualisation
- `scipy` — hierarchical clustering for dendrogram generation
- `pandas` — distance matrix and ranking table handling
- `matplotlib` — heatmap and dendrogram plotting
- `numpy` — numerical operations

## Status

Fixed in this branch, each fault now covered by `tests/test_distances.py`:

- **Two sequences with no overlapping sites were reported as identical.** With
  every shared column a gap, the distance came back 0.0 and the pair ranked as the
  closest in the output. Pairs with fewer than 50 comparable bases are now NaN,
  which the CSV leaves blank and the ranking puts last.
- **A saturated pair returned a sentinel of 5.0, and that set the scale.** The
  normalisation divided by the largest value, so one unmeasurable pair compressed
  every real distance. Saturated pairs are NaN too, and normalisation now ignores
  non-finite values.
- **A missing dependency was silently swallowed.** `except Exception` around the
  tree build hid the fact that biopython was not installed, and the star topology
  that replaced the neighbour-joining tree was presented as a tree. It now warns
  that the tree is a star topology and why. With biopython present the real NJ
  tree is built.
- Identical sequences gave `-0.0`; they now give `0.0`.

Known limits, unchanged:

- **Nothing is aligned.** Input must already be an alignment; the tool compares
  column by column.
- JC69 and K2P only, with no rate heterogeneity, no bootstrap and no model test.
- Branch lengths from the star-topology fallback are mean distances halved, which
  is not a phylogeny. Install biopython.
