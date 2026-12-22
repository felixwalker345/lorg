# Portfolio triage

This document records what was kept, what was cut, and why. It is the rationale
the root `README.md` points to.

The project began as ~100 one-directory-per-tool scaffolds with no shared
interface and no tests. Two rounds of triage reduced it to 16 tools.

## The test every tool has to pass

> Name the established package this would be cited instead of, and the
> de-extinction-specific reason it exists anyway.

If the second answer is "none," the tool is a wrapper and was cut. The
defensible niche is **degraded / ancient DNA + proxy-genome engineering** — the
setting where scikit-allel, PLINK, CRISPOR, BEAST and friends quietly assume
clean modern data and a single reference individual.

## Round 1 — remove the wrappers (~70 tools)

| Category | Count | Owned already by |
|----------|-------|------------------|
| Generic population genetics | 9 | scikit-allel / PLINK / ADMIXTURE / dadi / BEAST |
| Clinical / human-variant | 11 | VEP / CADD / SpliceAI / InterVar |
| Generic assembly / annotation / RNA-seq | 16 | QUAST / BUSCO / AGAT / RepeatMasker / WGCNA |
| Generic comparative genomics | 9 | OrthoFinder / CAFE / MCScanX / liftOver |
| Synthetic biology | 6 | COBRApy / Benchling |
| CRISPR cluster (near-duplicates) | 20 | CRISPOR / PrimeDesign / inDelphi / BE-Hive — consolidated into `proxy-edit-designer` |

That left a 31-tool target specification: 14 novel "Core" tools, 14
aDNA/proxy-aware "PIVOT" tools, and 3 shared-infrastructure items.

## Round 2 — build the easiest, cut the rest of the stubs

The 31-tool specification was mostly scaffolding: argument parsers and data
models with a `run_pipeline` that raised `NotImplementedError`. This round
implemented the tools whose method is self-contained — a VCF or table in, a
well-known or composite estimator out, with only numpy / pandas / scipy — and
cut the rest. Most of those need a heavy external baseline (BAM/pysam ingest,
phylogenetics, an MCMC clock). Three do not: `genome-edit-feasibility-scorer`,
`multiplex-edit-planner` and `population-viability-genomics-estimator` take plain
tables or VCFs, and were cut to keep the round small.

### Built out this round (6)

All consume a VCF, use standard or clearly-documented composite methods, ship a
`--demo` with planted ground truth, and have end-to-end tests on simulated data.
"Built" means the standard method. The ancient-DNA layers planned for the
kinship and Ne tools are not built; see each README's "Status".

| Tool | Method | Why it is "easy" |
|------|--------|------------------|
| `kinship-coefficient-calculator` | KING-robust, GRM, and method-of-moments IBD | closed-form; demo recovers duplicate 0.5 / parent-child 0.25 |
| `effective-population-size-estimator` | theta = 4Neμ (Watterson, Tajima) + LD-Ne (Waples 2006) | closed-form; demo recovers a planted Ne |
| `inbreeding-risk-forecaster` | F_ROH now + forward recurrence F_t = 1-(1-ΔF)^t(1-F0) | self-contained projection |
| `introgression-detector` | Patterson's D (ABBA-BABA) + block jackknife | standard statistic; demo plants and recovers P3→P2 gene flow; damage correction added later |
| `conservation-priority-ranker` | weighted composite of five standardised components | pure decision layer |
| `genetic-rescue-candidate-selector` | heterozygosity gain vs outbreeding-depression risk | pure decision layer |

### Cut this round (12 stubs)

| Tool | Cut because |
|------|-------------|
| `ancient-sample-authenticator` | needs BAM/pysam ingest and a damage model |
| `contamination-estimator` | faithful version wraps ANGSD / schmutzi / ContamMix likelihoods |
| `palaeogenomic-coverage-assessor` | samtools/pysam per-base depth, not a numpy problem |
| `ancestral-state-reconstructor` | ML ancestral reconstruction on a tree (PastML / FastML) |
| `ancestral-gene-content-reconstructor` | gene-family birth-death on a phylogeny (Count / BadiRate) |
| `lineage-divergence-dater` | Bayesian molecular clock / radiocarbon integration (BEAST / OxCal) |
| `gene-loss-detector` | whole-genome-alignment gene-loss calling (CESAR) + orthology |
| `adaptive-diversity-scorer` | depends on scikit-allel for the Fst/GEA baseline it classifies |
| `regulatory-rewiring-analyser` | needs enhancer orthology mapping to be meaningful |
| `genome-edit-feasibility-scorer` | project-level integrator; depends on the cut edit-burden inputs |
| `multiplex-edit-planner` | germline-scale batch scheduler; depends on the CRISPR inputs |
| `population-viability-genomics-estimator` | overlaps the kept decision tools; MVP modelling is not a quick win |

The cut tools remain recoverable from git history (branch `triage-refactor` and
earlier) if a later round implements them properly.

## Round 3 — audit the ten tools that were kept, not written

Rounds 1 and 2 judged the kept tools by what their READMEs claimed. This round
ran them on inputs with a known answer. **Seven of the ten were producing wrong
numbers without any error or warning** — which is worse than a stub, because a
stub cannot be believed.

| Tool | What it got wrong | Now |
|------|-------------------|-----|
| `proxy-species-edit-burden-calculator` | the headline count tracked `--n-samples`, not divergence: 724 variants for 3 real differences; one 6 bp deletion fabricated 23 more; nothing could be called synonymous | contiguous windows with carried indel offset, padded edges, affine gaps, real codon context — counts are now exact on known input |
| `genetic-rescue-viability-estimator` | no randomness in the simulation, so the "95% CI" had zero width; the score compared against the start instead of the no-rescue baseline, so every input scored 0/100; FROH was F plus noise | binomial drift, baseline comparison, F from 1 - Hobs/Hexp, invented FROH removed |
| `large-insert-tolerance-predictor` | loci absent from the genome ranked **first**; `--insert-size` did not exist on the documented entry point; regulatory proximity was ATG motifs, so missing data scored better than data | absent loci skipped, flag added, elements taken from the GFF3, size penalty rescaled |
| `erv-risk-mapper` | ages drawn from `random.Random(hash(...))`, so the same ERV was dated 29.22, 50.0 and 13.98 mya in three identical runs | age from LTR divergence, or nothing; `--window-size` now works |
| `phylogenetic-distance-estimator` | pairs with no overlapping sites reported as distance 0 and ranked closest; a saturation sentinel of 5.0 set the normalisation scale; a missing biopython was swallowed | NaN for unmeasurable pairs, finite-only normalisation, a loud warning |
| `regulatory-element-conservation-scorer` | crashed on a `track` line and on a missing contig, then scored the missing one as "diverged"; scanned one strand | all handled; both strands scanned |
| `synteny-block-visualiser` | identity hardcoded to 1.0; blocks bridged a 10 kb insertion; inversion coordinates wrong at both ends | measured seed coverage, a gap limit, coordinates within 2 bp |

`roh-interpreter` and `positive-selection-signal-detector` were also fixed:
runs of homozygosity spanned centromeres, and the selection test called 42-67%
of neutral genes significant. `ancient-dna-damage-classifier` and
`proxy-edit-designer` have **not** been audited.

Each tool's README now carries a "Status" section with its faults and its
remaining limits. Three limits could not be fixed without building a method the
tool never had: there is no sequence aligner behind the regulatory and
phylogenetic tools, the motif scores are not calibrated, and the ERV k-mer
signatures fire on at least half of random 5 kb windows. Those are now stated
rather than implied away.

## What ships now

16 tools (see the root `README.md` tables), the `proxy-edit-designer` CRISPR
consolidation (salvaged kernels, with two modules still stubs), the
`deextinct_core` shared data model, and `validation/`, which holds two
published-data checks (`aadr_introgression.py`, `published_genomes.py`) and is
otherwise stubs.

Fifteen of the sixteen have tests, 101 in all. Two have been checked against
published human genomes. `ancient-dna-damage-classifier` has never been checked
at all, and the root `README.md` says so.
