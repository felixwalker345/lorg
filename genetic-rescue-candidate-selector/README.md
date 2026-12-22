# Genetic Rescue Candidate Selector

Ranks donor populations for genetic rescue of an inbred recipient by balancing expected heterozygosity gain, kinship distance, ecotype compatibility, and outbreeding depression risk.

## Overview

Given genomic data for a recipient (inbred) population and a set of candidate donor populations, this tool scores each donor on a composite rescue index and recommends the best candidates for managed translocations.

## Approach

**Inputs:** VCF of the recipient population; VCFs of candidate donor populations; optional population metadata (`--pop-map`).

**Core method:** For each donor–recipient pair: (1) **Kinship** is computed using the KING estimator; donors with kinship ≥ 0.25 (close relatives) are penalised; donors with very low kinship (effectively unrelated) are favoured for heterozygosity gain but assessed for outbreeding depression risk. (2) **Expected heterozygosity gain** = He_recipient_post − He_recipient_pre under a simple mixing model. (3) **Ecotype compatibility** — donor and recipient are compared on available ecotype/subspecies labels; mismatches penalise the score. (4) **Geographic proximity** — a distance decay is applied if coordinates are available. A composite rescue score is computed; donors ranked first are recommended as transplant candidates.

**Outputs:** TSV of ranked donor candidates with sub-scores (`rescue_candidates.tsv`); optional gain-against-risk plot.

**How it ships:** `python run_selector.py --recipient recipient.vcf --donors donor1.vcf donor2.vcf`; `main.py` delegates to `src.pipeline.main()` which loads `run_selector.py` via `importlib`.

## Usage

```bash
# Rank donors for genetic rescue
python run_selector.py --recipient recipient.vcf --donors donor1.vcf donor2.vcf -o results/

# Synthetic demo (no real input required)
python run_selector.py --demo -o results/
```

## Dependencies

- pandas>=2.0.0
- numpy>=1.24.0
- scipy>=1.10.0
- matplotlib>=3.7.0

## Status

Implemented. The score is a heuristic and has not been tested against real rescue
outcomes.

- The `--pop-map` TSV has a `population` column (the donor VCF name without `.vcf`)
  and either `ecotype_match` and `geographic_distance_km`, or `ecotype`,
  `latitude` and `longitude` with a row for the recipient (`--recipient-pop`).
- `--fst-scale` (default 0.45) is the Fst at which divergence alone gives the
  maximum outbreeding risk. It is a judgement call with no published source, and it
  was chosen so that the demo ranks as intended. At 0.15 the demo's near-clone
  donor ranks first; from 0.20 to 0.60 the two well-matched donors do. Check your
  ranking at several values.
- KING kinship between populations is usually negative, so the 0.25 cut-off only
  catches donors that share close relatives with the recipient.
- Only sites present in every VCF are used; call all populations jointly.

The Hudson Fst used here gives 0.139 (Yoruba and European), 0.110 (European and Chinese)
and 0.002 (European and British) on 1000 Genomes chromosome 22, in line with published
values (`python validation/published_genomes.py CACHE_DIR`).
