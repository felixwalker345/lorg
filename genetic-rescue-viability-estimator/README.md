# Genetic Rescue Viability Estimator

Estimates the likely success and population-genetic outcome of a genetic rescue intervention in an endangered or functionally extinct population, modelling how introduction of new genetic material will reduce inbreeding depression, restore heterozygosity, and improve long-term viability. This tool helps conservation managers and de-extinction teams evaluate whether genetic rescue is a viable near-term intervention and model expected outcomes before committing resources to translocation or assisted reproduction programmes.

## Inputs

- Population genotype data in VCF format (all sampled individuals)
- Optional pedigree file or kinship matrix in CSV format
- Demographic parameters: current population size (N), target population size, number of rescue individuals to introduce, number of generations to simulate
- Optional: donor population VCF if distinct from the recipient population
- Parameters: selection coefficient against inbred individuals, number of simulation replicates

## Outputs

- Inbreeding coefficient (F) estimates per individual in CSV format
- Projected heterozygosity and inbreeding trajectories over the specified generation range (CSV and plot)
- A genetic rescue viability score summarising the expected magnitude of improvement
- A visualisation of pre- and post-rescue heterozygosity distributions and inbreeding decline (PNG/SVG)
- A simulation summary report with confidence intervals across replicates

## Method

Computes individual inbreeding coefficients using both ROH-based (FROH) and genomic relatedness matrix approaches. Estimates current heterozygosity and effective population size (Ne). Simulates forward-in-time population genetics under a Wright-Fisher model incorporating the rescue individuals' genotypes. Models inbreeding depression as a fitness function of F. Tracks heterozygosity, F, and population persistence probability across generations. Aggregates replicates to produce mean trajectories and confidence intervals for the viability score.

## Dependencies

- `pandas` — genotype table handling and output formatting
- `numpy` — Wright-Fisher simulation and matrix operations
- `scipy` — statistical summaries and confidence interval computation
- `scikit-allel` — VCF parsing, ROH detection, and population genetic statistics
- `matplotlib` — trajectory and distribution visualisations
- `networkx` — pedigree graph construction and relatedness computation

## Status

Fixed in this branch, each fault now covered by `tests/test_inbreeding_and_drift.py`:

- **The "95% confidence interval across replicates" had zero width.** The
  simulator took a random generator and never used it, so every replicate ran the
  same deterministic recursion and `--n-replicates 1` and `1000` gave identical
  output. Each generation now draws the realised heterozygosity from a binomial,
  which is what the Wright-Fisher model says, and the interval has width.
- **The viability score could never show a benefit.** It compared the final
  inbreeding against the starting value. Inbreeding only accumulates, so the
  result was negative and clipped to zero: every input, rescue or no rescue,
  scored 0/100 and graded F. It now compares against the same population
  simulated without rescue, which is the only thing a rescue can be credited for.
- **Missing genotypes counted as inbreeding.** F was `1 - H_obs` with no-calls in
  the denominator but never in the numerator, so a sample heterozygous at every
  site it was called at, and missing elsewhere, scored F = 0.5. F is now
  `1 - H_obs/H_exp` from the allele frequencies, with no-calls excluded.
- **FROH was invented.** The reported "FROH" was F plus Gaussian noise of standard
  deviation 0.02. A truly outbred sample was given "Min FROH 0.0061". That
  function now raises, the pipeline no longer calls it, and the report labels the
  column F, which is what it holds.
- **An empty or monomorphic VCF produced a full report.** A header-only file gave
  F = 0.5 for every sample and a confident recommendation; an all-homozygous file
  gave F = 1.0 though it carries no information about inbreeding. Both are now
  refused with a message saying why.

Known limits, unchanged:

- F from `1 - H_obs/H_exp` is negative when a sample is more heterozygous than its
  own allele frequencies predict, which a handful of individuals does easily. The
  projection is started from 0 in that case and says so.
- No relatedness matrix, pedigree input, donor VCF or persistence probability
  exists, though the plan above lists all four.
- The real ROH functions in `src/froh_calculator.py` are still not reachable from
  the CLI; use `inbreeding-risk-forecaster` for F_ROH.
- Everything here is tested on simulated data only.
