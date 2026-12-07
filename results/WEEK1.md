# Week 1 results (2026-12-06)

All AUROCs below have 95% CIs from 1,000 cluster-bootstrap resamples over **genes**. "Within-gene" =
mean AUROC over genes with ≥5 pathogenic and ≥5 benign variants. Raw numbers: `e1_pg.csv`,
`e1_pg_repro.csv`, `e2_clinvar_am.csv`.

## Sanity check: ProteinGym reproduced

Per-protein mean AUC from ProteinGym's own clinical scores matches their published table to within
0.002 for all 13 models they rank (e.g. ESM-1b 0.893 vs 0.892, EVE 0.914 vs 0.914, PoET 0.921 vs 0.920).

## E1: ProteinGym clinical set (62k variants, 2,525 proteins, ClinVar ≈2023)

- **Knowing only the gene gets 0.847 global AUROC** (gene prior = fraction pathogenic among the
  other labelled variants in the same gene; CI 0.834–0.858). This is a conservative version: leaving
  each variant out slightly penalises it.
- Unsupervised protein models beat that by only **0.03–0.07 globally**: ESM-1b 0.910 (+0.063),
  EVE 0.901 (+0.054), GEMME 0.908 (+0.061), TranceptEVE-L 0.877 (+0.029), PoET 0.917 (+0.070).
  Within genes they do *better* (0.91–0.94): they rank variants well inside a gene but don't put
  genes on a common scale.
- Supervised tools trained on ClinVar/HGMD-like labels (MetaRNN 0.979, BayesDel-addAF 0.971, REVEL
  0.949) look best, but these variants overlap their training data (type 1 circularity). Only the
  temporal holdout can test them; that needs scores for new variants (dbNSFP isn't usable here).
- Seven published tools (LIST-S2, PrimateAI, MutationTaster, LRT, FATHMM, DANN, MPC) score **at or
  below the gene prior** globally.
- Label-free baselines are weak: gnomAD constraint 0.608, BLOSUM62 0.666, constraint + substitution
  logistic regression (gene-grouped CV) 0.754.

## E2: current ClinVar + temporal holdout, AlphaMissense (CC BY 4.0 per Zenodo)

ClinVar 2026-12 missense SNVs, GRCh38, ≥1 star, no conflicts: 203k variants (62k pathogenic). "New" =
labelled P/LP/B/LB now but not labelled in the 2025-01 release: 61k variants. AlphaMissense covers 97%.
The gene prior for new variants uses **only 2025-01 labels**.

| set | AlphaMissense | gene prior (2025-01 labels) | AM + gene prior | constraint + subst |
|---|---|---|---|---|
| all (n=196k) | 0.965 (0.961–0.968) | 0.926 (0.918–0.932) | 0.983 | 0.778 |
| new since 2025-01 (n=59k) | 0.972 (0.968–0.975) | **0.919 (0.909–0.928)** | 0.983 (0.981–0.985) | 0.788 |
| new, in genes with no earlier labels (n=2.5k, 103 path) | 0.992 (0.986–0.996) | 0.500 | 0.992 | 0.794 |
| within-gene, new (260 genes) | 0.956 (0.948–0.963) | — | — | 0.741 |

**What this says so far**
1. On variants classified after 2025-01, a lookup of "how often was this gene's variants pathogenic
   before" gets 0.92 AUROC with no variant information at all. AlphaMissense adds +0.05.
2. AlphaMissense and the gene prior are complementary (0.983 together), so AlphaMissense is *not*
   just encoding the gene, and it holds up within genes (0.956).
3. AlphaMissense on new variants is *higher* than on old ones. That is suspicious, not reassuring:
   the likely cause is that many new benign labels come from population-frequency rules, and
   AlphaMissense is trained with population frequency as a signal. **Next check: remove variants with
   gnomAD AF > 1e-4 and re-score** (planned leakage check).

Gotchas: within-gene AUROC for the leave-one-out gene prior is an artefact (0.00–0.04) and should be
read as "not applicable". The AlphaMissense file header says CC BY-NC-SA 4.0 while Zenodo says
CC BY 4.0. Treat it as non-commercial and don't redistribute scores; only the filtered lookup is kept
locally (`data/am_clinvar.parquet`, 1.6 MB, gitignored).

## Next (week 2)

- gnomAD allele frequencies for the ClinVar set (per-variant API or a filtered sites file) → the
  AF > 1e-4 check.
- ESM-2 (35M → 650M) scored locally on the new variants, so a label-free protein model gets the same
  temporal test as AlphaMissense.
- popEVE scores if downloadable.
- DMS anchor (E3).
