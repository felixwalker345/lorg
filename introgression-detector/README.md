# Introgression Detector

Detects gene flow between populations using Patterson's D-statistic and f4-ratio in a four-population ABBA-BABA framework.

## Overview

Given a multi-population VCF and a population map, this tool computes genome-wide and sliding-window ABBA-BABA statistics to identify evidence of introgression between a putative donor population (P3) and one of two target populations (P1/P2), using an outgroup to polarise alleles.

## Approach

**Baseline:** Dsuite (Malinsky et al. 2021) and ADMIXTOOLS2 (Patterson et al. 2012;
Maier et al. 2023) implement D-statistic and f4-ratio tests. This tool has its own
small implementation of D and f_G and does not call Dsuite.

**Damage correction:** Deamination makes a true C read as T (and G as A), so a damaged
population appears to share alleles with whichever population really carries the T.
Given a damage rate per ancient sample, the tool removes the expected effect from each
sample's calls at C/T and G/A sites. ABBA − BABA equals (p2 − p1)(p3 − pO), which is
linear in each frequency, so D stays unbiased when the corrected values go in.

- If damage is on both sides of the test (P1 or P2, and also P3 or the outgroup), the
  correction would need sites where no sample showed a damaged base, and a
  variants-only VCF leaves those out. The tool then uses transversions only.
  `--fixed-sites` lifts this for capture panels or all-sites VCFs.
- No corrected result is called significant unless transversions alone point the same
  way (Z ≥ 2). If the two disagree (|Z| ≥ 2) only transversions are used, except with
  `--fixed-sites`, where it is a warning: capture panels can choose transitions and
  transversions differently, and then they disagree without any damage.
- D is reported uncorrected, corrected and from transversions alone.

**Inputs:** Multi-population VCF of bi-allelic SNPs; TSV mapping sample IDs to population labels (columns: sample, population); optional TSV of damage rates.

**Core method:** For each SNP, ABBA (ancestral in P1, derived in P2 and P3) and BABA (derived in P1 and P3, ancestral in P2) patterns are counted. D = (nABBA − nBABA) / (nABBA + nBABA); significant positive D indicates P3→P2 gene flow. Block jackknife (100 blocks) provides standard errors and Z-scores; |Z| ≥ 3 is called significant, subject to the damage check above. `--test f4_ratio` adds the introgressed fraction as f_G (Green et al. 2010; Martin et al. 2015), splitting P3 in two. Introgressed segments are runs of windows whose D differs from both zero and the genome-wide D, at a 5% familywise error rate.

**Outputs:** TSV of window-level D statistics (`introgression_windows.tsv`); genome-wide summary (`introgression_summary.tsv`); segments (`introgressed_segments.tsv`); optional window plot.

**How it ships:** `python run_detector.py variants.vcf --pop-map populations.tsv`; `main.py` delegates to `src.pipeline.main()` which loads `run_detector.py` via `importlib`.

## Usage

```bash
# Detect introgression across populations
python run_detector.py variants.vcf --pop-map populations.tsv --p1 EUR --p2 EAS --p3 NEA --outgroup CHI -o results/

# Synthetic demo (no real input required)
python run_detector.py --demo -o results/

# Ancient samples: correct for damage
python run_detector.py variants.vcf --pop-map populations.tsv --damage damage.tsv -o results/

# Synthetic damaged P2, no gene flow
python run_detector.py --demo-damage -o results/

# Use f4-ratio instead of D-statistic
python run_detector.py variants.vcf --pop-map populations.tsv --test f4_ratio -o results/
```

The damage table lists the damaged samples only. Give either `damage_rate`, the chance
that a call over a true C shows T, or `profile`, a path (relative to the table) to the
`summary_report.json` from `ancient-dna-damage-classifier` or a `DamageProfile` JSON:

```text
sample	damage_rate	profile
ANC01	0.012
ANC02		anc02/summary_report.json
```

A profile gives the rate for a randomly sampled read. That suits pseudo-haploid calls
from untrimmed, double-stranded, non-UDG libraries. For diploid calls at high coverage,
trimmed reads or UDG-treated libraries the real rate is much lower: set `damage_rate`
yourself or use `--transversions-only`. Pseudo-haploid calls may be coded `1` or `1/1`.

## Dependencies

- pandas>=2.0.0
- numpy>=1.24.0
- scipy>=1.10.0
- matplotlib>=3.7.0

## Status

Implemented, and checked on published human genomes and on simulations.

### Published genomes

Allen Ancient DNA Resource v62, 1.15 million autosomal sites, chimpanzee outgroup.
Reproduce with `python validation/aadr_introgression.py CACHE_DIR`.

| Test | Result |
|---|---|
| Neanderthal ancestry in French, against Yoruba | 1.9% ± 0.3, Z = 6.9 (published estimates are about 2%) |
| Neanderthal ancestry in Han, against Yoruba | 2.1% ± 0.3, Z = 6.4 |
| Yoruba and Esan; French and British; French and Sardinian | none, \|Z\| < 1 |
| Two ancient Europeans, good genomes | 1.9% ± 0.3 |
| The same two people, untreated libraries with damage | 1.8% ± 0.4 after correction |
| Three people, good genome against own damaged library (9 tests) | none significant, largest \|Z\| 1.4 |

- **Damage was about 1% per call** in these three untreated libraries, and it acted as
  modelled: an excess of C→T and G→A, raising D where T or A is the new allele and lowering it
  where C or G is.
- **The correction made little difference here.** Those two effects nearly cancel, so
  uncorrected D was not significantly wrong either (largest |Z| 2.2 in the nine
  self-comparisons). It matters more with heavier damage, or damage on both sides.
- **Contamination is not modelled and can double the answer.** With the Goyet and Spy
  Neanderthals as P3, French ancestry reads 4.7%. Spy carries a present-day human
  signal of about 4% and Goyet about 1.6%, in transversions too, so it is not damage.
- The segment finder reported nothing on this panel, which is too sparse for it. It has
  not been checked on whole genomes.

### Simulations

In 24 simulated datasets per row, with
two thirds of variable sites being transitions, the number called significant was:

| Simulation | Uncorrected | This tool |
|---|---|---|
| No gene flow, no damage | – | 0 |
| No gene flow, P2 damaged 3% | 2 | 0 |
| No gene flow, P2 damaged 10% | 23 | 0 |
| No gene flow, P1 damaged 10% | 24 | 1 |
| No gene flow, P3 damaged 10% | 0 | 0 |
| No gene flow, P2 and P3 damaged 3% | 24 | 0 (transversions) |
| No gene flow, P2 damaged 10%, given as 8% | 23 | 0 |
| No gene flow, P2 damaged 10%, given as 2% | 23 | 4 |
| No gene flow, P2 damaged 3%, given as 10% | 2 | 4 |
| 10% gene flow, P2 damaged 10% | 24 | 23 |
| 10% gene flow, P1 damaged 10% | 0 | 22 |
| 10% gene flow, P2 and P3 damaged 3% | 24 | 16 (transversions) |

- **A badly wrong damage rate can still mislead**, as the "given as" rows show.
- The uncertainty of the damage rate is not carried into the standard error.
- Not modelled: contamination, reference bias, CpG-specific damage, and single-stranded
  libraries when the rate comes from a profile.
- Not implemented: calls to Dsuite, RND_min and Dfoil.

Without damage or gene flow, 80 simulated datasets gave no significant D and 2 with a
segment. The simulations have independent sites; the segment test assumes LD is short
relative to 20 informative SNPs.
