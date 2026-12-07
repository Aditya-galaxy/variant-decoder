# Week 3 results (2026-12-07): regulatory variants (Q2)

Data: TraitGym (Benegas et al. 2025, MIT licence, HF `songlab/TraitGym`). Mendelian set: 338 causal
noncoding variants for Mendelian traits, each with 9 controls matched on consequence and distance to TSS
(3,380 total). Complex set: 1,140 fine-mapped causal variants for complex traits, controls also matched on
MAF and LD score (11,400 total). Only the small precomputed score files were downloaded (18 MB); no
embeddings. Code `src/e5_traitgym.py`, table `results/e5_traitgym.csv`.

## Reproduction

TraitGym's own metric (per-chromosome AUPRC, weighted by variants per chromosome) matches the published
value **exactly** for all 7 models checked (CADD 0.712 / 0.250, phyloP-241m 0.696 / 0.227, GPN-MSA,
Borzoi, Enformer, Evo 2 40B, Nucleotide Transformer).

## E5: zero-shot scores vs a single conservation score

Pooled AUPRC with 95% CI from 1,000 resamples of **match groups** (a causal variant plus its 9 controls),
and the paired difference vs phyloP-241m (conservation across 241 mammals). Random = 0.10.

| model | Mendelian AUPRC | vs phyloP-241m | complex AUPRC | vs phyloP-241m |
|---|---|---|---|---|
| CADD | 0.694 (0.651–0.740) | +0.021 (−0.001…0.043) | 0.236 (0.215–0.259) | **+0.024 (0.010…0.036)** |
| **phyloP-241m (baseline)** | 0.673 (0.627–0.720) | – | 0.212 (0.194–0.236) | – |
| GPN-MSA | 0.649 | −0.025 (−0.060…0.014) | 0.208 | −0.004 (−0.022…0.013) |
| Enformer | 0.380 | −0.294 | 0.224 | +0.012 (−0.015…0.038) |
| Borzoi | 0.411 | −0.262 | 0.217 | +0.004 (−0.023…0.031) |
| Evo 2 40B | 0.498 | −0.175 | 0.128 | −0.084 |
| Evo 2 7B / 1B | 0.334 / 0.119 | −0.34 / −0.55 | 0.103 / 0.091 | −0.11 / −0.12 |
| Nucleotide Transformer | 0.084 | −0.589 | 0.092 | −0.120 |
| HyenaDNA, Caduceus, SpeciesLM, AIDO.DNA | 0.08–0.12 | ≈ −0.56 | 0.09–0.10 | ≈ −0.12 |
| s_het (gene constraint) | 0.131 | −0.542 | 0.118 | −0.095 |

**What this says**
1. **No DNA model beats one conservation score without training.** Only CADD, which itself includes
   conservation, is CI-clearly above phyloP-241m, and only on complex traits (+0.024). Borzoi and
   Enformer tie it on complex traits and lose badly on Mendelian. GPN-MSA, which is built on alignments,
   ties it.
2. **Single-sequence DNA language models are near random** (AUPRC 0.08–0.12 vs 0.10 random), except Evo 2,
   which gains with size (1B 0.12 → 7B 0.33 → 40B 0.50 on Mendelian) but is still 0.17 below phyloP.
3. **Gene-level information is useless here by design.** The controls share the gene context, so s_het
   is near random. The variant-level question is clean here, unlike in ClinVar.
4. By consequence class (complex): Borzoi is best in promoters (PLS 0.318 vs phyloP 0.261) and
   non-coding exons (0.285 vs 0.175), the classes where an expression model should help. Evo 2 40B is
   weakest on distal enhancers (dELS 0.094 vs phyloP 0.267), matching TraitGym's report. Per-class n is
   small (32–314 causal variants), so these are hints.

## E6: AlphaGenome Atlas (2026-12-07)

`src/alphagenome_atlas.py` fetched precomputed Atlas outputs for all 14,780 TraitGym variants (100% covered):
the **AVI score** and its 18 inputs (10 AlphaGenome track summaries such as DNase, ATAC, CAGE, ChIP and splicing; plus
AlphaMissense, Cactus 241-way, phastCons 470-way and coding flags). Code `src/e6_alphagenome.py`; tables
`results/e6_alphagenome.csv`, `results/e6_by_consequence.csv` (summary metrics only). gnomAD AF for the
variants came from `src/fetch_af_traitgym.py`.

**The Mendelian set has a frequency shortcut.** Every Mendelian control has gnomAD AF ≥ 0.05, while the
causal variants have almost none (90th percentile 1e-4). "1 − AF" alone gets **AUPRC 1.000** there. AVI is
trained on allele-frequency proxy labels (rare = impactful), so its Mendelian number is not a fair test of
biology. CADD has a related issue. The complex set is matched on frequency (median AF 0.21 for causal and
control variants; frequency alone gets 0.101, random level), so **it is the fair test.**

| score (complex traits, fair test) | AUPRC (95% CI) | vs phyloP-241m |
|---|---|---|
| **AVI score** | **0.278 (0.256–0.303)** | **+0.066 (0.049…0.082)** |
| rank(phyloP) + rank(AlphaGenome tracks), fixed sum, nothing fitted | 0.240 | +0.028 (0.011…0.045) |
| CADD | 0.236 | +0.024 (0.010…0.036) |
| phyloP-241m (= AVI's Cactus input; sanity check: identical) | 0.212 | – |
| AlphaGenome tracks only (max over 10 track features, rank) | 0.205 | −0.007 (−0.032…0.018) |
| best single track (CAGE) | 0.226 | +0.013 (−0.014…0.041) |
| other single tracks (DNase, ATAC, ChIP, RNA-seq, contact maps) | 0.18–0.20 | −0.02 to −0.03 |
| frequency only | 0.101 | −0.111 |

Paired: AVI − CADD = +0.042 (0.024…0.060); AVI − fixed sum = +0.038 (0.023…0.052).

**What this says**
1. **AVI is the first score here to clearly beat conservation on the fair test**, and it beats CADD
   too (+0.042). This is the best number in E5–E6.
2. **The gain comes from combining, not from AlphaGenome's predictions alone.** AlphaGenome's own track
   predictions tie phyloP (−0.007), like Borzoi and Enformer in E5. Conservation plus tracks with a
   fixed rule gives +0.028 (about CADD's level). AVI's learned weighting adds another +0.038 on top.
3. **By class (complex):** AVI leads phyloP in every class with ≥30 causal variants. It is largest in
   distal enhancers (dELS 0.361 vs 0.267, n=314) and promoters (PLS 0.352 vs 0.261), where Evo 2 was
   weakest. dELS_flank (0.172 vs 0.150) gains least.
4. **Mendelian (shortcut-affected, for reference):** AVI 0.714 vs phyloP 0.673 (+0.040, 0.008…0.073); AVI
   vs CADD +0.020 (not significant). AlphaGenome tracks alone 0.391. A Mendelian benchmark with
   frequency-matched controls is needed before reading any frequency-aware score on it.

Caveats: AVI's training (AF proxy labels, chromosome partitions) is described in the AlphaGenome Atlas
preprint (medRxiv 2026.09.16.26363192); its labels are not trait labels, so there is no direct label
overlap with TraitGym. Whether TraitGym's chromosomes fall in AVI's held-out partition was not checked.

## E7: saturation-mutagenesis MPRA (2026-12-07)

Data: Kircher et al. 2019 (MaveDB, **CC0**): every possible SNV in 21 human promoters and enhancers, effect =
log2 fold change in reporter expression. One score set per element (first replicate/condition), 29,434 SNVs.
hg38 locations from MaveDB metadata; every element matched the Ensembl reference on the plus strand (identity
99.8–100%). Scores: AlphaGenome Atlas (all variants covered), CADD v1.7 via its API (non-commercial; kept local),
phyloP-241m = the Atlas's Cactus 241-way input. Code `src/fetch_mpra.py`, `src/fetch_cadd_mpra.py`,
`src/e7_mpra.py`; tables `results/e7_mpra.csv`, `results/e7_mpra_by_element.csv`.

Metric: per element, Spearman between score and |measured effect|, and AUROC for significant variants
(p < 1e-5, Kircher's cut-off; 20 elements with ≥10). Mean over elements; 95% CI and paired differences from
2,000 resamples of elements.

| score | mean Spearman (95% CI) | vs phyloP | elements better than phyloP | mean AUROC | vs phyloP |
|---|---|---|---|---|---|
| best single AlphaGenome track (CAGE) | **0.277 (0.202–0.350)** | +0.164 (0.097…0.239) | 18/21 | 0.717 | +0.149 |
| AlphaGenome tracks only (max-rank, nothing fitted) | 0.261 (0.194–0.323) | +0.148 (0.085…0.217) | 18/21 | 0.710 | +0.142 (0.090…0.194) |
| AVI score | 0.239 (0.171–0.303) | +0.126 (0.085…0.167) | 18/21 | 0.677 | +0.109 |
| phyloP + tracks, fixed rank sum | 0.234 | +0.121 | 19/21 | 0.674 | +0.107 |
| CADD | 0.122 | +0.009 (−0.013…0.035) | 10/21 | 0.608 | +0.041 |
| distance to element centre | 0.121 | +0.008 (−0.060…0.085) | 10/21 | 0.597 | +0.030 |
| phyloP-241m | 0.113 (0.064–0.166) | – | – | 0.568 | – |

**What this says**
1. **On measured regulatory effects, AlphaGenome's own predictions beat conservation clearly**: mean
   Spearman 0.26 vs 0.11, better in 18 of 21 elements. Every chromatin/expression track does about as well
   (0.25–0.28). CADD and a position-in-element baseline are no better than phyloP.
2. **This is the reverse of TraitGym (E6).** There, AlphaGenome's tracks only tied phyloP and the gain came
   from AVI's combination with conservation. Here, adding conservation or frequency-trained weighting (AVI, rank
   sum) *lowers* the score slightly (0.239 and 0.234 vs 0.261; this difference was not tested). An MPRA
   measures the molecular effect in a reporter, which is what the tracks predict. Causal trait variants
   also need the effect to matter for fitness, which is what conservation captures.
3. **Most of the signal sits in a few elements.** AlphaGenome does well in promoters (F9, GP1BB, MSMB,
   PKLR, TERT: 0.33–0.50 where phyloP gets 0.02–0.16) and the SORT1 enhancer (0.47 vs −0.11). Every score is
   near zero in BCL11A, FOXE1, both MYC enhancers, RET and ZRS. Those elements have few significant variants,
   or their activity depends on a cell type the tracks may not cover.
4. Absolute numbers are modest: the best mean Spearman is 0.28.

Caveats: this Kircher set is the CAGI5 regulation challenge data, which is widely used to evaluate models.
AlphaGenome was not trained on it, but model choices may have been checked against it, so this is not a fully
blind test. Track maxima are taken over all cell types, not the cell line used in each MPRA.

Terms shape the analysis (accepted 2026-12-07): individuals and non-commercial use only; no clinical use;
outputs (except the AVI Score) may not train variant-effect models, so it is evaluated **zero-shot only**
(no logistic regression stacking on its outputs). Outputs may be published with a notice that they are
subject to the AlphaGenome Output Terms of Use; we publish only summary metrics, with that notice, and
keep per-variant scores local (`data/`, gitignored). The key is personal: never shared or committed.
The conservation question is answered by comparing AlphaGenome against phyloP and, if the Atlas
returns its score's components, by removing the conservation part.

Notice: AlphaGenome outputs summarised above (AVI score and its features) are used subject to the
[AlphaGenome Output Terms of Use](https://deepmind.google.com/science/alphagenome/output-terms). Only
aggregate metrics computed from them are reported here; no outputs were modified or redistributed.
