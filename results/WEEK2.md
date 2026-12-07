# Week 2 results (2026-12-06)

All CIs: 1,000 cluster-bootstrap resamples over genes. Raw numbers: `e2b_combined.csv`,
`e3_model_level.csv`, `e3_gene_level.csv`, `e3b_gene_level.csv`.

## New data

| source | what | coverage of ClinVar missense (203k) | terms |
|---|---|---|---|
| gnomAD v2.1.1 exome + genome AF via MyVariant.info | allele frequency (max of the two; absent = 0) | all | gnomAD open; MyVariant free API |
| popEVE v1.1 GRCh38 (+ its EVE and ESM-1v inputs) | missense scores, cross-gene scale | 81% | no data licence stated; local use only |
| ESM-2 35M, run here (MPS) | label-free log-likelihood ratio on MANE proteins | 99.6% | MIT |
| ESM-2 150M, run here | same | 99.6% (85 min on MPS) | MIT |

42% of benign ClinVar missense variants have gnomAD AF > 1e-4, but only 1.3% of pathogenic ones.

## E2b: every model on the same variants

Common subset = variants scored by AlphaMissense, popEVE and ESM-2 35M (158k; 49k new since 2025-01).
"Rare" = gnomAD AF ≤ 1e-4. Gene prior uses only 2025-01 labels.

| set | AlphaMissense | popEVE | ESM-2 150M | ESM-2 35M | gene prior only | constraint + subst |
|---|---|---|---|---|---|---|
| new | 0.975 (0.973–0.977) | 0.947 (0.941–0.954) | 0.877 (0.866–0.888) | 0.792 (0.776–0.810) | 0.925 (0.916–0.933) | 0.791 |
| new, rare | 0.976 (0.974–0.979) | 0.950 (0.943–0.956) | 0.883 (0.871–0.894) | 0.799 (0.781–0.815) | 0.925 (0.915–0.933) | 0.792 |
| within-gene, new (203 genes) | 0.962 | 0.945 | 0.845 | 0.765 | – | 0.739 |
| model + gene prior, new | 0.985 | 0.976 | 0.964 | 0.950 | – | – |

**Findings**
1. **The frequency shortcut is not the explanation.** Dropping variants with AF > 1e-4 leaves every
   number unchanged (AlphaMissense 0.975 → 0.976). Week 1's guess was wrong. AlphaMissense still scores
   *higher* on new variants than on old ones (0.975 vs 0.967 overall). A remaining explanation to test:
   since the 2022 ClinGen calibration, labs use REVEL/AlphaMissense as PP3/BP4 evidence when classifying,
   so new labels may partly be *made from* these scores. This would be a third kind of circularity and
   needs submission-level evidence codes (ClinVar `submission_summary`).
2. **popEVE, built to rank variants across genes, does not beat AlphaMissense across genes** (0.947 vs
   0.975 on new variants), and adding the gene prior still lifts it by +0.03. It does not use all the
   gene information available.
3. **Knowing the gene is worth more than a small protein language model.** The gene prior (0.925) beats
   ESM-2 35M (0.792) by a wide margin; ESM-2 35M + gene prior reaches 0.950. The ESM-2 scorer was
   checked: masked-marginal and wild-type-marginal scores agree (Spearman 0.98, same AUROC on 2,820
   variants in 40 proteins), and on ProteinGym's clinical variants it gets 0.739 where ESM-1b (650M)
   gets 0.917. The small model really is weak here. **Size helps a lot but not enough:** ESM-2 150M
   reaches 0.877 on new variants (+0.085 over 35M; within-gene 0.845), still 0.05 *below* the gene prior.
   With the gene prior it reaches 0.964. A label-free protein LM needs to be ≥650M before it can beat
   "which gene is it" across genes (ESM-1b 650M: 0.910 vs 0.847 in E1).

## E3: deep mutational scans as an anchor

- **Model level (5 models in both ProteinGym benchmarks: EVE, ESM-1b, GEMME, TranceptEVE-L, PoET):**
  ranking by mean Spearman on 96 human DMS assays gives exactly the within-gene ClinVar ranking
  (Spearman 1.0) but not the global ClinVar ranking (0.1). That supports Livesey & Marsh's claim that
  DMS agreement measures within-gene skill and that global ClinVar AUROC mixes in gene effects.
  n = 5 models, so suggestive only.
- **Gene level: not answerable with this data.** Only 10–13 human genes have both a ProteinGym DMS
  and ≥5 pathogenic + ≥5 benign ClinVar variants. Correlations are 0.15 (ESM-2 35M) and −0.04
  (AlphaMissense), with CIs spanning about −0.6 to 0.7. To test this properly needs MaveDB's larger set of
  human assays (SGE data especially), planned for week 3 alongside the noncoding work.

## Next

- ~~Rerun E2b when ESM-2 150M finishes~~ done 2026-12-07 (table above).
- Test the "labels made from predictions" explanation: ClinVar submission evidence (PP3/BP4 mentions)
  vs AlphaMissense performance.
- Week 3 per plan: TraitGym + AlphaGenome API (Q2).

## E4: are new labels made from the predictions? (2026-12-07)

Data: ClinVar `submission_summary` (per-lab submissions). Each variant is tagged by the free-text rationale
of the submissions that count toward its label: **cites a predictor** (PP3/BP4, REVEL, in silico, SIFT,
PolyPhen, CADD, "predict", "algorithm", …), **description without predictor**, or **no description**.
Code: `src/build_evidence.py`, `src/e4_circularity.py`; tables `e4_circularity.csv`, `e4_gaps.csv`.

- 79% of new labels (since 2025-01) cite a predictor, against 58% of older ones. Only 0.1% name
  AlphaMissense; REVEL is named in 3%. One lab (Ambry Genetics) contributes 53% of the new labels, mostly
  benign calls that cite in-silico evidence.

AUROC by group (common subset scored by all models; gap CIs = 1,000 gene-bootstrap resamples):

| period | evidence group | n | AlphaMissense | popEVE | ESM-2 35M | gene prior | AM − gene prior | AM − ESM-2 |
|---|---|---|---|---|---|---|---|---|
| old | cites predictor | 64,001 | 0.981 | 0.945 | 0.778 | 0.940 | 0.041 (0.036–0.047) | 0.203 |
| old | description, no predictor | 13,429 | 0.950 | 0.905 | 0.725 | 0.916 | 0.034 (0.020–0.049) | 0.226 |
| old | no description | 32,189 | 0.941 | 0.897 | 0.722 | 0.888 | 0.053 (0.044–0.064) | 0.219 |
| new | cites predictor | 38,335 | 0.987 | 0.966 | 0.807 | 0.941 | 0.046 (0.038–0.055) | 0.180 |
| new | description, no predictor | 2,517 | 0.895 | 0.838 | 0.694 | 0.840 | 0.055 (0.021–0.091) | 0.202 |
| new | no description | 7,947 | 0.925 | 0.872 | 0.741 | 0.866 | 0.059 (0.042–0.080) | 0.184 |

**What this says**
1. **No sign of AlphaMissense-specific circularity.** Labels that cite predictors are easier for *every*
   score, including the gene prior and ESM-2, which no lab uses. AlphaMissense's lead over the gene prior
   (0.04–0.06) and over ESM-2 (0.18–0.23) is the same in every group, within CIs. AlphaMissense isn't
   named in labels anyway.
2. **Week 1's puzzle is a change in what gets labelled, not leakage.** In matched groups AlphaMissense is
   *not* better on new labels: 0.987 vs 0.981 when predictors are cited, but 0.895 vs 0.950 and 0.925 vs
   0.941 when they aren't. The new set looks easier only because it is 79% predictor-citing, mostly bulk
   benign calls from one lab.
3. **Honest number for hard cases:** on new labels whose rationale doesn't cite predictors (10.5k
   variants), AlphaMissense gets 0.90–0.93 and the gene prior 0.84–0.87. popEVE is no better than the
   gene prior in any group except predictor-citing new labels (+0.025).
4. **Evaluation advice that follows:** any ClinVar benchmark should report results by evidence group or
   by submitter. A single headline AUROC mostly reflects how many easy, predictor-backed benign calls it
   contains.

Caveats: the tag is a text match. "No description" variants may still have used predictors, and
"predict" can match non-missense reasoning. Groups differ in genes and pathogenic share, so compare gaps
within a row rather than raw AUROCs across rows.
