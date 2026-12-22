# Large Insert Tolerance Predictor

Predicts whether a specified genomic locus can tolerate the insertion of a large exogenous DNA segment — such as a multi-gene expression cassette or a reconstructed genomic interval — without disrupting local gene expression, chromatin architecture, or regulatory networks. This tool addresses the practical challenge that large inserts used in de-extinction workflows (e.g. inserting entire mammoth-specific gene clusters) carry a higher risk of position-effect variegation and regulatory interference than single-nucleotide edits.

## Inputs

- Target locus coordinates in BED format (chromosome, start, end)
- Reference genome assembly in FASTA format
- Insert size in base pairs
- Optional: ATAC-seq or FAIRE-seq chromatin accessibility signal in BigWig or BED format
- Optional: existing gene annotation in GFF3 format
- Parameters: window radius around insertion site (default 500 kb), gene density weight, regulatory proximity penalty radius

## Outputs

- A tolerance score (0–100) for each candidate insertion site within the specified window
- A feature annotation table listing nearby genes, enhancers, CTCF sites, and repeat elements per candidate site (CSV)
- A locus context visualisation showing the scored insertion window with annotated features (PNG/SVG)
- A ranked list of recommended insertion sites with rationale

## Method

Analyses a window around the target locus for features that predict insertion intolerance: gene density, proximity to known regulatory elements (promoters, enhancers, insulator sequences), repetitive element content, and, if provided, chromatin accessibility signal. Each feature contributes a weighted penalty or bonus to the tolerance score. Sites within DNase-I hypersensitive or ATAC-seq accessible regions are penalised as likely active regulatory space. Sites in gene deserts with low regulatory element density are scored as high tolerance. Scores are aggregated into a composite tolerance index.

## Dependencies

- `biopython` — FASTA I/O and sequence feature extraction
- `pybedtools` — interval intersection and annotation overlap
- `pyBigWig` — BigWig chromatin accessibility signal reading
- `pandas` — feature annotation table construction
- `numpy` — weighted scoring calculations
- `matplotlib` — locus context and score visualisation

## Status

Fixed in this branch, each fault now covered by `tests/test_scoring.py`:

- **Loci absent from the reference scored highest.** A locus on an unknown contig,
  or past the end of a real one, yielded an empty sequence; zero motif counts then
  read as perfect complexity and zero GC as neutral chromatin. A locus on
  "chrZZZ" and one at chr1:900000 ranked first and second, above a real gene
  desert. Such loci are now skipped with a warning.
- **`--insert-size` did not exist on the documented entry point.** Insert size,
  the tool's whole subject, was pinned at 10 kb for anyone using
  `run_predictor.py`. The flag is now there.
- **The size penalty spent nearly all its range in the first kilobase.** It took
  the log of the excess over the 5 kb threshold, so 5001 bp scored 0.94 and
  6000 bp scored 0.40: a 6 kb insert was penalised almost as hard as a 100 kb one.
  It now uses the log of the size ratio, so each doubling costs about the same.
- **The regulatory-proximity score was noise, and inverted.** Every ATG and
  TATAAA counted as a regulatory element; those occur every few hundred bases by
  chance, so the nearest was always adjacent and the score was 0 for all 192 real
  windows and 15 for the 253 windows with no sequence at all, making missing data
  score better than data. Elements now come from the GFF3, and with no annotation
  the score is reported as unknown rather than guessed.
- **The rationale contradicted the row.** "No overlapping genes" was printed
  whenever the gene score was 0.7 or more, while a single overlapping gene only
  costs 0.25, so rows reading `n_genes,1` carried it anyway. It now keys off the
  gene count, and says "no annotation available" when no GFF3 was given.

Known limits, unchanged:

- Chromatin state is inferred from GC content. No ATAC, FAIRE or BigWig input
  exists, though the plan above lists them.
- Scores are on 0-1, not the 0-100 the plan describes.
- With no GFF3 the gene-density component is 1.0, which flatters every locus; the
  rationale now marks those rows, but the composite still includes it.
- Everything here is tested on simulated sequence only.
