# Effective Population Size Estimator

Estimates effective population size (Ne) from SNP data using Watterson's estimator, Tajima's estimator, or LD-based Ne.

## Overview

Given a VCF of SNPs, this tool computes the site frequency spectrum (SFS), derives nucleotide diversity statistics (θW, θπ), and converts them to Ne using a user-supplied mutation rate and generation time. An LD-based method is also supported.

## Approach

**Baseline:** NeEstimator (Do et al. 2014) and PSMC (Li & Durbin 2011) estimate
Ne from contemporary and diploid-heterozygosity data respectively. This tool does
not re-implement their algorithms — it calls NeEstimator and provides a PSMC-style
HMM that can call samtools/bcftools for input preparation.

**Novel layer:** Kept *only* for the temporal/aDNA Ne angle. The de-extinction-specific
additions: (1) ancient-tip sampling — Ne estimation from a time series of ancient
samples (pseudo-haploid calls at low coverage) using a temporal-samples extension
of the LD-Ne estimator; (2) low-coverage correction for heterozygosity bias; (3)
output framed as a Ne trajectory feeding `genetic-rescue-viability-estimator` and
`inbreeding-risk-forecaster` rather than as a standalone statistic. The parts of
this tool that duplicate NeEstimator on modern diploid data should not be published.

**Inputs:** VCF of bi-allelic SNPs (mono- or multi-sample).

**Core method:** Watterson's θW uses the number of segregating sites and Tajima's θπ the average pairwise differences; both convert to Ne via θ = 4Neμ, using the surveyed length given by `--callable-length`. The LD estimator uses pairs of loci on different chromosomes only, with the sampling correction of Waples (2006) and a jackknife over individuals; it reports no estimate when the interval includes an infinite Ne. The θ intervals ignore linkage between sites and are too narrow on real data.

**Outputs:** TSV of Ne estimates per method (`ne_estimates.tsv`); the folded SFS (`sfs.tsv`) with an optional plot.

**How it ships:** `python run_estimator.py variants.vcf`; `main.py` delegates to `src.pipeline.main()` which loads `run_estimator.py` via `importlib`.

## Usage

```bash
# Estimate Ne from a real VCF
python run_estimator.py variants.vcf --callable-length 2400000000 -o results/

# Synthetic demo (no real input required)
python run_estimator.py --demo -o results/

# Use LD-based method with custom generation time
python run_estimator.py variants.vcf --method ld_based --generation-time 25 -o results/
```

## Dependencies

- pandas>=2.0.0
- numpy>=1.24.0
- scipy>=1.10.0
- matplotlib>=3.7.0

## Status

Implemented for contemporary diploid samples. Not implemented from the plan above:

- The whole temporal/ancient-DNA layer: time-series sampling, the low-coverage
  correction and the Ne trajectory.
- PSMC (`--method psmc` reports that it is unavailable) and calls to NeEstimator.

In simulated populations with Ne of 50, 100 and 200 (50 sampled, 800 unlinked
loci), the LD method recovered 49, 104 and 220 on average.

Checked on published human genomes (`python validation/published_genomes.py CACHE_DIR`):

- Theta methods, 1000 Genomes chromosome 22: about 22,600 to 25,400 for Yoruba and
  14,400 to 17,400 for European and Chinese groups, with diversity of 0.0008 to 0.0011
  per bp. These are long-term averages. They need complete sequence data; a genotyping
  panel of chosen sites gives meaningless values.
- LD method: 32 (Surui) and 66 (Pima), against no upper limit for French, Yoruba and
  Han. Samples were 8 to 42 people and some may be related, which lowers the estimate,
  so read the small values as "small" and no more.
