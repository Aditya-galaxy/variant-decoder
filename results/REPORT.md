# Is it the variant or the gene? Variant effect models against honest baselines

December 2026. Everything ran on one 8 GB MacBook Air, using precomputed scores, free APIs and small local
models. Week-by-week detail: [WEEK1.md](WEEK1.md), [WEEK2.md](WEEK2.md), [WEEK3.md](WEEK3.md).

## Summary

1. **On ClinVar missense variants, most of the headline number is the gene.** A lookup of how often a gene's
   *earlier* variants were pathogenic gets **0.92 AUROC** on variants first classified after January 2025,
   using no information about the variant itself. AlphaMissense gets 0.975, so its real lead is about
   **+0.05**. It holds up within genes (0.96) and adds to the gene prior (0.985 together). popEVE (0.947)
   is closer to the gene prior than to AlphaMissense. ESM-2 150M (0.877) is below it.
2. **The newest labels look easy for a reason unrelated to the models.** 79% of post-2025 labels cite
   computational predictors, mostly bulk benign calls from one lab. Every score, including the gene prior,
   does better on those. AlphaMissense's lead is the same with or without predictor citations, so there is
   no sign of it being circular. On new labels that don't cite predictors, it gets 0.90–0.93.
3. **Without training, no DNA model beats one conservation score on matched trait variants** (TraitGym).
   Only scores trained on top of conservation do: CADD by +0.024, and AlphaGenome's AVI score by **+0.066**,
   the best number here. AlphaGenome's own track predictions only tie conservation.
4. **On measured regulatory effects (MPRA) the order flips.** AlphaGenome's tracks beat conservation
   clearly (Spearman 0.26 vs 0.11, better in 18 of 21 elements). Adding conservation doesn't help there.
   AlphaGenome predicts the molecular effect, and conservation says whether that effect matters for
   fitness. Trait variants need both.
5. **TraitGym's Mendelian set has an allele-frequency shortcut.** Every control is common (AF ≥ 5%), so
   frequency alone gets AUPRC 1.000. Any score that learns from frequency (AVI, CADD) should be judged on
   the frequency-matched complex-trait set instead.

## Q1: variant or gene? (ClinVar missense)

**Data.** ClinVar 2026-12 missense SNVs on GRCh38 with ≥1 review star and no conflicts: 203k variants, 62k of
them pathogenic. "New" means labelled now but not in the 2025-01 release (61k). The gene prior for new
variants uses 2025-01 labels only. All CIs come from 1,000 cluster-bootstrap resamples over genes.
"Within-gene" means mean AUROC over genes with ≥5 pathogenic and ≥5 benign variants.

| score | new since 2025-01 | within-gene (new) | + gene prior |
|---|---|---|---|
| AlphaMissense | **0.975** (0.973–0.977) | 0.962 | 0.985 |
| popEVE v1.1 | 0.947 (0.941–0.954) | 0.945 | 0.976 |
| **gene prior (2025-01 labels only)** | **0.925** (0.916–0.933) | n/a | – |
| ESM-2 150M (run here) | 0.877 (0.866–0.888) | 0.845 | 0.964 |
| ESM-2 35M (run here) | 0.792 (0.776–0.810) | 0.765 | 0.950 |
| gnomAD constraint + substitution, logistic regression | 0.791 | 0.739 | – |

Common subset scored by all models (158k variants, 49k new). From [e2b_combined.csv](e2b_combined.csv).

- **ProteinGym check (E1).** ProteinGym's own clinical AUROCs reproduce within 0.002. On their set (ClinVar
  around 2023), the gene prior gets 0.847. Unsupervised models beat it by only 0.03–0.07 globally (ESM-1b
  0.910, EVE 0.901, PoET 0.917), but they do better within genes (0.91–0.94). Seven published tools
  (LIST-S2, PrimateAI, MutationTaster, LRT, FATHMM, DANN, MPC) score at or below the gene prior.
- **Frequency is not the explanation (E2b).** Dropping variants with gnomAD AF > 1e-4 changes nothing
  (AlphaMissense 0.975 → 0.976), even though 42% of benign variants have AF > 1e-4 against 1.3% of
  pathogenic ones.
- **Labels made from predictions? (E4).** Per-lab ClinVar submission text was tagged by whether it cites
  predictors. AlphaMissense − gene prior is 0.04–0.06 in every group, within CIs, and AlphaMissense is named in
  only 0.1% of new labels. The new set looks easier only because 79% of it cites predictors.

| new labels, by evidence | n | AlphaMissense | gene prior | gap (95% CI) |
|---|---|---|---|---|
| cites a predictor | 38,335 | 0.987 | 0.941 | 0.046 (0.038–0.055) |
| description, no predictor | 2,517 | 0.895 | 0.840 | 0.055 (0.021–0.091) |
| no description | 7,947 | 0.925 | 0.866 | 0.059 (0.042–0.080) |

- **DMS anchor (E3).** For the 5 models scored in both ProteinGym benchmarks, ranking by mean Spearman on
  96 human deep mutational scans matches the within-gene ClinVar ranking exactly (ρ = 1.0) but not the global
  one (ρ = 0.1). That fits Livesey & Marsh's argument. n = 5 models, so this is suggestive only. A gene-level
  test was not possible: only 10–13 genes have both a DMS and enough ClinVar variants.

**Answer to Q1.** Global ClinVar AUROC mostly reflects which gene a variant is in. The honest comparison is
model vs gene prior on temporally held-out variants: that gap is +0.05 for AlphaMissense, +0.02 for popEVE,
and negative for ESM-2 up to 150M. Any ClinVar benchmark should report the gene-prior baseline and results
split by evidence group or submitter.

## Q2: do DNA models beat conservation on regulatory variants?

### TraitGym (E5, E6)

Each causal noncoding variant comes with 9 controls matched on consequence and distance to the TSS (complex
traits are also matched on MAF and LD). Random AUPRC is 0.10. CIs come from 1,000 resamples of match groups.
TraitGym's own per-chromosome metric reproduces their published values exactly for all 7 models checked.

| score | Mendelian AUPRC | complex AUPRC | complex vs phyloP-241m (95% CI) |
|---|---|---|---|
| **AlphaGenome AVI score** | 0.714 ⚠ | **0.278** | **+0.066 (0.049…0.082)** |
| phyloP + AlphaGenome tracks, fixed rank sum | 0.580 | 0.240 | +0.028 (0.011…0.045) |
| CADD | 0.694 ⚠ | 0.236 | +0.024 (0.010…0.036) |
| Enformer / Borzoi | 0.380 / 0.411 | 0.224 / 0.217 | +0.012 / +0.004 (CIs span 0) |
| **phyloP-241m** | 0.673 | 0.212 | – |
| GPN-MSA | 0.649 | 0.208 | −0.004 |
| AlphaGenome tracks only (max-rank) | 0.391 | 0.205 | −0.007 (−0.032…0.018) |
| Evo 2 40B | 0.498 | 0.128 | −0.084 |
| other DNA language models (NT, HyenaDNA, Caduceus, …) | 0.08–0.12 | 0.09–0.10 | ≈ −0.12 |
| allele frequency only | **1.000** | 0.101 | −0.111 |

⚠ = learns from allele frequency, which separates the Mendelian controls by construction. AVI − CADD on complex
traits = +0.042 (0.024…0.060).

### Saturation-mutagenesis MPRA (E7)

Kircher et al. 2019 tested every SNV in 21 human promoters and enhancers (29,434 variants, MaveDB, CC0). The
metric is per-element Spearman between the score and |measured log2 fold change|, averaged over elements, with
CIs from 2,000 resamples of elements.

| score | mean Spearman (95% CI) | vs phyloP | elements better than phyloP |
|---|---|---|---|
| AlphaGenome CAGE track | **0.277** (0.202–0.350) | +0.164 | 18/21 |
| AlphaGenome tracks only (max-rank) | 0.261 (0.194–0.323) | +0.148 (0.085…0.217) | 18/21 |
| AVI score | 0.239 | +0.126 | 18/21 |
| CADD | 0.122 | +0.009 (n.s.) | 10/21 |
| distance to element centre | 0.121 | +0.008 (n.s.) | 10/21 |
| phyloP-241m | 0.113 | – | – |

**Answer to Q2.** It depends on what is measured. For molecular effect in a reporter, AlphaGenome's
predictions clearly beat conservation. For which variants cause traits, they only tie it, and the gain
comes from combining them with conservation in a trained score (AVI). DNA language models trained on single
sequences are near random on TraitGym. Evo 2 improves with scale but is still 0.17 below phyloP on Mendelian
traits.

## What was not done

- **Q3 (splicing)** was a stretch goal and was not started.
- **Leave-one-chromosome-out CV** from the plan wasn't needed: nothing in Q2 was fitted. Every comparison is
  zero-shot or a fixed rule. AlphaGenome's terms also forbid training on its outputs (except AVI).
- **ESM-2 650M** was not run (8 GB RAM). E1 suggests about 650M is where a label-free protein model starts
  to beat the gene prior globally (ESM-1b 0.910 vs 0.847).
- **AVI held-out chromosomes**: whether TraitGym variants fall on chromosomes AVI held out was not checked.
- **E3 at gene level** needs more human DMS/SGE assays than ProteinGym has.

## Caveats

- **The headline +0.05 is variant-weighted, and that weighting does most of the work.** Scoring one
  variant per gene puts the gene prior at 0.860 and AlphaMissense at 0.982, a gap of +0.12
  (`src/e2c_gene_weighted.py`, `results/e2c_gene_weighted.csv`). The prior's apparent strength comes
  from genes that contribute many new variants, which are the genes whose old-label counts make the
  prior confident. Read the +0.05 as a statement about this benchmark's composition, not about what a
  missense predictor knows.
- **"New" is membership in the 2025-01 release, not a judgment date.** 28.3% of new variants carry a
  `LastEvaluated` date before 2025-01-01 and 4.8% before AlphaMissense's September 2023 release, which
  is consistent with submission lag but also with a record having been present and unaggregated. Since
  `build_clinvar.py` keeps only labelled-and-starred 2025-01 records, a variant absent from ClinVar and
  one present as a 0-star or conflicting record are indistinguishable here. How many new variants had
  no 2025-01 record at all is not established, and it is the number that would settle whether the test
  set is unseen by AlphaMissense. The gap is stable across both date strata (0.050 and 0.046).
- **The test set is dominated by one laboratory.** Ambry Genetics is the top submitter for 27,309 of
  48,799 variants (56.0%), 98.2% of them benign, so their benign calls are 75.8% of every benign variant
  in the set. AlphaMissense scores 0.992 on that slice (1.8% pathogenic) and 0.932 on the rest (60.2%
  pathogenic), so 0.975 averages two unlike populations. Clustering the bootstrap by submitter rather
  than by gene widens the gap interval from 0.042-0.060 to 0.031-0.101
  (`results/e2c_gap_clustering.csv`); the gap survives, the stated precision does not.
- The gene prior uses earlier labels from the same database. It is a baseline, not a usable predictor for
  genes with no labelled history (there AlphaMissense gets 0.99 on 2.5k variants).
- The predictor-citation tag (E4) is a text match on submission descriptions.
- The Kircher MPRA set is the CAGI5 regulation challenge data, widely used to check models, so E7 is not
  fully blind.
- AlphaMissense's licence is stated inconsistently (CC BY 4.0 on Zenodo, CC BY-NC-SA in the file header),
  and popEVE states no data licence. Both were used locally only, and no per-variant scores are published.

## Licences and terms

ClinVar (NCBI, public), ProteinGym (MIT; clinical scores derive from dbNSFP 4.4a, academic), gnomAD (open),
TraitGym (MIT), MaveDB Kircher 2019 sets (CC0), CADD v1.7 (free for non-commercial use), AlphaMissense and
popEVE (local use only, see above). Only aggregate metrics are reported here.

AlphaGenome outputs summarised here (AVI score and its features) are used subject to the
[AlphaGenome Output Terms of Use](https://deepmind.google.com/science/alphagenome/output-terms). Only aggregate
metrics computed from them are reported; no outputs were modified or redistributed. This is non-commercial
research and not for clinical use.
