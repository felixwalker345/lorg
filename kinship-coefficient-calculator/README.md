# Kinship Coefficient Calculator

Calculates pairwise kinship coefficients for all samples in a multi-sample VCF and classifies relationships by degree.

## Overview

Given a multi-sample VCF of LD-pruned SNPs, this tool computes pairwise kinship using the KING-robust estimator (or genomic relatedness matrix / IBD segments) and assigns each pair to a relationship class: identical twins, 1st-degree, 2nd-degree, 3rd-degree, or unrelated.

## Approach

**Baseline:** KING (Manichaikul et al. 2010), READ (Monroy Kuhn et al. 2018), and
lcMLkin (Lipatov et al. 2015) estimate kinship from modern diploid, ancient
pseudo-haploid, and low-coverage genotypes respectively. This tool does not
re-implement those estimators — it wraps READ/lcMLkin for aDNA mode and KING for
modern comparisons.

**Novel layer:** Novel *only* as aDNA kinship at low coverage. The publishable
contribution is the *unified interface* that selects the appropriate estimator
(KING for diploid, READ/lcMLkin for pseudo-haploid low-coverage) based on the
sample's coverage and genotyping mode, and expresses the output as a relationship
class with confidence intervals adjusted for the lower effective marker count in
aDNA. This matters for de-extinction pedigree inference where mixing kinship
estimates from tools designed for different data types produces unreliable results.

**Inputs:** Multi-sample VCF of LD-pruned bi-allelic SNPs (recommended ≥ 10 k SNPs after pruning).

**Core method:** KING-robust kinship is φ̂ = (N_AaAa − 2·N_IBS0) / (N_Aa(i) + N_Aa(j)), over sites called in both samples (Manichaikul et al. 2010). `IBD` mode gives method-of-moments IBD proportions (π0, π1, π2), and `genomic_relatedness` gives the GRM halved to the kinship scale; both take allele frequencies from the input samples, so they need more than a handful of them. Relationship thresholds follow KING conventions: φ > 0.354 (identical), > 0.177 (1st degree), > 0.0884 (2nd degree), > 0.0442 (3rd degree).

**Outputs:** TSV of pairwise kinship coefficients above the threshold (`kinship_pairs.tsv`); optional heatmap of the kinship matrix.

**How it ships:** `python run_calculator.py samples.vcf`; `main.py` delegates to `src.pipeline.main()` which loads `run_calculator.py` via `importlib`.

## Usage

```bash
# Calculate kinship for all sample pairs
python run_calculator.py samples.vcf -o results/

# Synthetic demo (no real input required)
python run_calculator.py --demo -o results/

# Use IBD method
python run_calculator.py samples.vcf --method IBD -o results/
```

## Dependencies

- pandas>=2.0.0
- numpy>=1.24.0
- scipy>=1.10.0
- matplotlib>=3.7.0

## Status

Implemented for diploid calls. Not implemented from the plan above:

- READ / lcMLkin for pseudo-haploid data. KING needs heterozygous calls, so pairs
  without any are reported as not estimated.
- Confidence intervals on kinship.

Checked on published human genomes (`python validation/published_genomes.py CACHE_DIR`)
with KING: 0.50 for the same person in two published datasets, 0.23 for two brothers
(0.25 expected), and no more than 0.00 for 84 other pairs. The GRM and IBD methods have
been tested on simulated data only.
