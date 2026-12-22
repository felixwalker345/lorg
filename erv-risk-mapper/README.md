# ERV Risk Mapper

Identifies and risk-scores endogenous retrovirus (ERV) elements within a target genome assembly, assessing their potential for reactivation or mobilisation during genome engineering. In de-extinction and gene therapy contexts, inadvertent activation of ERV loci can pose biosafety risks or disrupt gene expression; this tool provides a systematic landscape of ERV locations, families, estimated age, and activity risk before editing campaigns begin.

## Inputs

- Target genome assembly in FASTA format
- Optional genome annotation file in GFF3 or BED format
- An ERV/repeat reference database (e.g. Dfam HMM library or a custom RepeatMasker library in FASTA)
- A minimum LTR identity threshold parameter for classifying recently active elements

## Outputs

- A BED file of all annotated ERV loci with family and subfamily labels
- A per-element activity risk score table in CSV format (columns: locus, family, LTR integrity, estimated insertion age, risk tier)
- A genome-wide risk map plot showing ERV density and risk tiers per chromosome (PNG/SVG)
- A summary report listing high-risk loci recommended for manual review

## Method

Aligns the query genome against the ERV reference database using profile HMM searches. Clusters hits into full-length or solo-LTR elements. Estimates insertion age from the LTR-LTR divergence under a neutral substitution rate. Scores activity risk based on LTR completeness, open reading frame integrity, and proximity to active chromatin regions if annotation is supplied. Elements are tiered into low, moderate, and high risk categories.

## Dependencies

- `biopython` — FASTA I/O and sequence utilities
- `pandas` — locus table construction and filtering
- `numpy` — numerical scoring
- `matplotlib` — risk map and chromosome density plots
- `pybedtools` — BED interval operations and overlap analysis
- `hmmer` (external binary, called via subprocess) — profile HMM searches against ERV database

## Status

Fixed in this branch, each fault now covered by `tests/test_age_and_windows.py`:

- **Insertion ages were invented and changed between runs.** `estimate_age` drew
  from `random.Random(hash(...))`, which Python salts per process, so the same ERV
  was dated 29.22, 50.0 and 13.98 million years in three identical runs, and the
  risk tier moved with it. Age is now computed from the divergence between the two
  LTR sequences, and returns nothing at all unless both are supplied: an ERV's age
  cannot be guessed from its coordinates.
- **A missing age no longer flatters the score.** The composite is now the mean of
  the components that could be measured, so an undated ERV is not given a neutral
  age score it did not earn.
- **`--window-size` was accepted and ignored.** The scan was pinned at 5 kb. The
  flag is now carried through to the detector.

Known limit, measured and recorded in the tests:

- **The family signatures are too short to be specific.** Detection needs three of
  five motifs of six to eight bases, which random sequence satisfies in at least
  half of 5 kb windows. These hits are a screen to narrow down where to look, not
  evidence that an ERV is present; a real analysis needs RepeatMasker or Dfam.
- No ORF-level reconstruction, no Dfam or RepBase lookup, no recombination
  modelling, all of which the plan above describes.
- Everything here is tested on simulated sequence only.
