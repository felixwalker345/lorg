# Inbreeding Risk Forecaster

Forecasts inbreeding risk for a population by estimating current inbreeding from runs of homozygosity, inferring Ne, and projecting future inbreeding accumulation.

## Overview

Given a population VCF, this tool estimates FROH (from ROH), Fis (from heterozygosity), derives effective population size, and projects the expected increase in inbreeding over a user-defined number of generations to classify current and future risk.

## Approach

**Inputs:** VCF of SNPs for the target population.

**Core method:** Per-individual ROH are detected using a sliding-window approach (default ≥ 1.5 Mb, the usual cut-off for parental relatedness; shorter runs are mostly ancient background). Runs never cross more than 1 Mb without sites, and breaks of up to 0.5 Mb from genotyping errors are bridged. Sex chromosomes are ignored. FROH = Σ ROH_length / covered autosome length. Fis is computed from observed vs. expected heterozygosity. Ne comes from LD between chromosomes. If that is unresolved, a rough heuristic from ROH length and burden (1 cM per Mb) is used and labelled `roh_heuristic`. Future inbreeding is projected using the Wright formula: ΔF per generation = 1/(2Ne). Risk thresholds: critical (F > 0.25, Ne < 50); high (F > 0.125, Ne < 100); moderate (F > 0.0625, Ne < 200); low otherwise.

**Outputs:** TSV of per-individual ROH and FROH (`inbreeding_stats.tsv`); forecast (`inbreeding_forecast.json`, `f_trajectory.tsv`); optional projection plot.

**How it ships:** `python run_forecaster.py variants.vcf`; `main.py` delegates to `src.pipeline.main()` which loads `run_forecaster.py` via `importlib`.

## Usage

```bash
# Forecast inbreeding risk
python run_forecaster.py variants.vcf -o results/

# Synthetic demo (no real input required)
python run_forecaster.py --demo -o results/

# Project over 100 generations with generation time 2 years
python run_forecaster.py variants.vcf --n-generations 100 --generation-time 2.0 -o results/
```

## Dependencies

- pandas>=2.0.0
- numpy>=1.24.0
- scipy>=1.10.0
- matplotlib>=3.7.0

## Status

Implemented. FROH time series across generations are not supported. The genome
length behind FROH is the span of the variants without gaps over 1 Mb, not a reference
length. The demo has no LD signal, so its Ne comes from the heuristic.

Checked on 25 published human genomes (`python validation/published_genomes.py CACHE_DIR`):

- Long runs agree with the totals published in the Allen Ancient DNA Resource
  (correlation 0.99). The tool finds about 25% less length, partly because it measures
  Mb and the published totals are in cM.
- FROH is 0.002 to 0.026 in five people with no published long runs, and 0.26 in the
  most homozygous person.
- The projection has not been checked against a real population followed over time.
