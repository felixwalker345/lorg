# Conservation Priority Ranker

Ranks multiple populations by conservation urgency using a composite genomic priority score combining inbreeding, Ne, adaptive diversity, unique alleles, and threat status.

## Overview

Given VCFs for multiple populations and optional metadata, this tool computes per-population genomic metrics, combines them into a weighted composite score, assigns each population to a conservation priority tier (critical/high/medium/low), and recommends management actions.

## Approach

**Inputs:** One or more population VCFs; optional metadata TSV (population size, IUCN/national threat status, geographic data).

**Core method:** Per-population metrics are computed: (1) inbreeding level (Fis); (2) effective population size (LD-based, else 0.2 × census size, with the source reported in `ne_source`); (3) diversity (expected heterozygosity); (4) unique allele fraction (alleles found only in this population, contributing irreplaceable diversity); (5) threat status (numeric mapping of IUCN categories). Metrics are normalised [0, 1] and combined with weights (inbreeding 30 %, Ne 25 %, adaptive diversity 20 %, unique alleles 15 %, threat status 10 %). Populations with composite score > 0.75 are critical; 0.5–0.75 high; 0.25–0.5 medium; < 0.25 low.

**Outputs:** TSV of ranked populations with tier and score breakdown (`conservation_priorities.tsv`); optional bar chart.

**How it ships:** `python run_ranker.py --vcfs pop1.vcf pop2.vcf pop3.vcf`; `main.py` delegates to `src.pipeline.main()` which loads `run_ranker.py` via `importlib`.

## Usage

```bash
# Rank populations by conservation priority
python run_ranker.py --vcfs pop1.vcf pop2.vcf pop3.vcf --metadata meta.tsv -o results/

# Synthetic demo (no real input required)
python run_ranker.py --demo -o results/
```

## Dependencies

- pandas>=2.0.0
- numpy>=1.24.0
- scipy>=1.10.0
- matplotlib>=3.7.0

## Status

Implemented, with one departure from the plan: `adaptive_diversity_score` is
expected heterozygosity only. An Fst-outlier fraction was planned, but small,
drifted populations produce outliers too, which would score them as adaptively rich.

- The metadata TSV has columns `population` (the VCF name without `.vcf`),
  `census_size` and `threat_status` (CR, EN, VU, NT, LC).
- Call all populations jointly. Only sites present in every VCF are used, so files
  that list only their own variants lose their private alleles.
- The Ne/census ratio of 0.2 and the weights are assumptions, not fitted values.

The Hudson Fst used here gives 0.139 (Yoruba and European), 0.110 (European and Chinese)
and 0.002 (European and British) on 1000 Genomes chromosome 22, in line with published
values (`python validation/published_genomes.py CACHE_DIR`).
The ranking itself has not been checked against real populations.
