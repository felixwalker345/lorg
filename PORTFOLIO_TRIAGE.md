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

## What ships now

16 tools (see the root `README.md` tables), the `proxy-edit-designer` CRISPR
consolidation (salvaged kernels, with two modules still stubs), the
`deextinct_core` shared data model, and `validation/`, which is stubs apart from
`aadr_introgression.py`.
