# Proxy Species Edit Burden Calculator

Calculates the total number and nature of genome edits required to transform a living proxy species genome toward the reconstructed genomic sequence of a target extinct species. This feasibility metric — the edit burden — is a key input for de-extinction project planning, helping teams assess whether a given proxy-target pair is tractable for CRISPR-based genome engineering within practical limits of current technology.

## Inputs

- Proxy species genome assembly in FASTA format
- Target species genome or consensus sequence in FASTA format (e.g. reconstructed from ancient DNA)
- Gene annotation files in GFF3 format for both species (optional but improves prioritisation)
- A BED file or gene list defining the regions of interest (e.g. protein-coding exons only)
- Parameters: minimum variant quality threshold, indel size classification boundaries

## Outputs

- A VCF file of all variants distinguishing proxy from target within the specified regions
- An edit burden summary table in CSV format broken down by variant class (SNV, small indel, structural variant)
- A prioritised edit list ranked by predicted phenotypic impact (using gene essentiality and conservation scores)
- A visualisation of edit density across chromosomes or target regions (PNG/SVG)

## Method

Performs pairwise genome alignment between proxy and target assemblies using an anchor-based approach. Calls variants in the aligned regions. Classifies variants by type and size. Annotates each variant with gene context, conservation score (phastCons or phyloP), and predicted functional impact (synonymous, nonsynonymous, splice, intergenic). Aggregates counts by category to produce the edit burden score. Optionally filters to a minimum edit set targeting coding regions only.

## Dependencies

- `biopython` — FASTA I/O and sequence comparison
- `pysam` — BAM/VCF handling
- `pandas` — variant table and summary statistics
- `numpy` — numerical aggregation
- `pyvcf` — VCF parsing and filtering
- `matplotlib` — edit density chromosome plot

## Status

Fixed in this branch, each fault now covered by `tests/test_variant_calling.py`:

- **The variant count was a function of `--n-samples`, not of divergence.**
  Windows were drawn at random with replacement and the de-duplication step only
  ran for chromosomes longer than the sampled span, which never happened for a
  short one. Two kilobases differing at exactly three sites were reported as 724
  variants. Windows now tile the chromosome once, end to end, and every window is
  aligned, so `--n-samples` no longer changes the answer and is ignored.
- **Indels threw the two genomes out of register.** Each window sliced proxy and
  target at the same offset, so after one deletion every later window reported
  fabricated indels: a single 6 bp deletion produced 25 variants, of which 23 were
  invented. Each window now starts in the target at the offset accumulated from
  the indels already called.
- **Window edges invented indels of their own.** A window aligned alone has no
  context past its ends, so its first and last bases aligned badly. Each window is
  now padded by 100 bp and only variants inside its core are kept.
- **A deletion could be split in two.** The aligner charged a flat penalty per gap
  base, which scores one gap of six bases the same as gaps of two and four, so the
  edit count came out too high. It now uses affine gap penalties (Gotoh 1982).
- **No variant could ever be synonymous.** The codon context handed to the impact
  annotator was the empty string, so every coding SNV took the "context too short"
  branch and came back non-synonymous. The aligner now passes the flanking bases.
- **Coordinates were one base out against the GFF3.** Variant positions are
  0-based and GFF3 features 1-based, compared without converting, so a variant on
  a feature's first base fell outside it. A SNV inside a single-base CDS was
  reported as regulatory; it is now coding.

Known limits, unchanged:

- Minus-strand CDS features are read in forward frame, so a synonymous call on a
  minus-strand gene is not reliable.
- Chromosomes are matched by name; nothing is aligned between differently named
  scaffolds.
- No conservation score (phastCons/phyloP), gene-essentiality table or BED region
  input exists, though the plan above lists all three.
- `estimated_crispr_cycles` divides the edit count by a hardcoded 10 edits per
  cycle. That number has no source and is an assumption, not a measurement.
- Indel records in `variants.vcf` are not valid VCF: they carry `REF=N`, `ALT=.`
  and no anchor base, and every record is genotyped `0/1` though a fixed
  difference between two species is not a heterozygote.
- Runtime is quadratic in the window size, so a mammalian genome is out of reach.
