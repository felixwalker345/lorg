# Regulatory Element Conservation Scorer

Scores the conservation of non-coding regulatory elements — including promoters, enhancers, silencers, and insulator sequences — across a set of species, distinguishing elements that are functionally conserved (motif intact, accessible chromatin) from those that have diverged. In de-extinction projects, regulatory conservation scoring identifies which control regions of a proxy genome can be retained without modification and which must be edited to match target-species regulatory logic, directly informing the non-coding component of the edit burden.

## Inputs

- Regulatory element coordinates in BED format for the reference species
- Genome assemblies in FASTA format for each species to compare
- A transcription factor motif database in MEME or JASPAR format
- Optional: chromatin accessibility data (ATAC-seq or DNase-seq peaks) in BED or BigWig format for one or more species
- Parameters: motif score threshold, minimum alignment identity for ortholog detection, species subset selection

## Outputs

- A per-element conservation score table in CSV format with columns: element ID, coordinates, motif presence per species, sequence identity, optional epigenomic signal correlation
- A heatmap of conservation scores across elements and species (PNG/SVG)
- A ranked list of poorly conserved elements recommended for manual review or targeted editing
- A motif presence/absence matrix per element per species (CSV)

## Method

For each regulatory element, extracts the orthologous sequence in each target species via pairwise alignment. Scans all orthologous sequences for the presence of transcription factor binding motifs using position weight matrix (PWM) scoring. Computes a conservation score as a weighted combination of: pairwise sequence identity, motif retention rate across species, and if provided, cross-species ATAC-seq signal correlation. Elements are classified as conserved, partially conserved, or diverged based on configurable thresholds.

## Dependencies

- `biopython` — FASTA I/O, pairwise alignment, and motif scanning
- `pandas` — score table and motif matrix construction
- `numpy` — PWM scoring and weighted aggregation
- `pyBigWig` — ATAC-seq BigWig signal extraction
- `pybedtools` — BED interval operations and cross-species overlap
- `matplotlib` — heatmap and ranking visualisation

## Status

Fixed in this branch, each fault now covered by `tests/test_scoring.py`:

- **A BED file with a `track` or `browser` line crashed the parser.** Those lines
  are part of the format and are now skipped.
- **A genome missing the element's contig crashed, and then scored it as
  divergent.** A missing contig now warns and the element is recorded as absent
  rather than as having diverged, which is a different finding.
- **Motifs were scanned on the forward strand only.** A transcription factor binds
  either strand, so a site on the reverse strand was missed. Both strands are now
  scanned and the strand is reported.
- **A missing motif key raised `KeyError`** when a species had no scan result.
- Elements whose coordinates run past the end of the sequence were silently
  truncated and scored; the truncation is now reported.

Known limits, unchanged:

- **Nothing is aligned.** Identity is computed column by column between sequences
  taken at the same coordinates, so it is only meaningful for genomes already in
  the same coordinate system.
- **"found" is not calibrated.** The score is the log-odds sum rescaled between
  the worst and best possible match, not a p-value; several of these motifs reach
  the default threshold in random sequence almost always. Treat motif retention as
  weak evidence.
- No phastCons/phyloP input, no real JASPAR matrices, and only five hardcoded
  PWMs.
