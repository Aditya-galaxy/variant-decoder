# variant-decoder: is it the variant or the gene? Testing variant effect models against honest baselines

Scoped 2026-12-06. About 4 weeks, all on this Mac (8 GB RAM, 8 CPUs, **~10 GB free disk**, slow
internet). Precomputed scores and free APIs first; local inference only for small models; cloud
GPU only if a step truly needs it, short and never pinned.

## The open problem

Many models now score what a DNA change does: AlphaMissense, ESM, popEVE and EVE for missense;
SpliceAI for splicing; Enformer, Borzoi, AlphaGenome and DNA language models (Nucleotide
Transformer, Evo 2, GPN-MSA) for regulatory variants. Their headline numbers are hard to trust:

- **Gene-level circularity.** In ClinVar many genes have almost only pathogenic or almost only
  benign variants. A score that just knows "which gene is this" gets a high AUROC without knowing
  anything about the variant (Grimm et al. 2015, "type 2 circularity"). Gene-level label imbalance
  is still flagged in 2025 assessments of CAGI6 predictors (Rastogi et al., Hum Genet 2025), and
  genome-wide calibration hides very uneven per-gene performance (Pejaver/REVEL–BayesDel study, 2024).
- **Functional assays as a clean anchor.** Livesey & Marsh (Genome Biol 2025) argue per-protein
  correlation with deep mutational scans (DMS) avoids both kinds of circularity and tracks clinical
  performance. ProteinGym (217 DMS assays) is built on this.
- **Noncoding is unsolved.** TraitGym (Benegas et al. 2025) found that on matched causal vs control
  regulatory variants, alignment/conservation-based scores (CADD, GPN-MSA, phyloP) are hard to beat,
  Evo 2 struggles on enhancer variants, and ensembles help. AlphaGenome (2025) and the AlphaGenome
  Atlas (Sept 2026, precomputed scores for ~9 B SNVs, with a score broken into parts that include
  conservation) came after TraitGym and have not been tested this way independently.
- **New models claim cross-gene ranking.** popEVE (Nat Genet, Nov 2025) explicitly claims to rank
  variants across genes on one scale. That is exactly where gene-level shortcuts would inflate scores.

## Questions

1. **Variant or gene? (recommended core question)** On ClinVar missense variants, how much of each
   model's AUROC survives (a) a gene-disjoint split, (b) within-gene scoring, and (c) variants first
   classified *after* each model was built? Does a "which gene + how constrained" baseline match the
   models on the global numbers?
2. **Do DNA models beat conservation on regulatory variants?** On TraitGym and MPRA saturation
   mutagenesis data, do AlphaGenome, Borzoi/Enformer, Nucleotide Transformer and Evo 2 beat phyloP +
   distance-to-TSS baselines once tested on held-out chromosomes/regions? How much of AlphaGenome's
   score is its conservation part?
3. **Splicing (stretch):** Does SpliceAI/OpenSpliceAI beat a "distance to the nearest splice site +
   canonical dinucleotide" baseline on saturation-genome-editing data (BRCA1 and others in MaveDB)
   and ClinVar splice-region variants?

Each answer counts either way. "AlphaMissense's ClinVar AUROC drops from 0.9 to 0.7 within genes
and a gene prior gets 0.85" is a result. So is "it holds up".

## Data (verify licences in week 1)

| dataset | what | size | source | licence |
|---|---|---|---|---|
| ClinVar `variant_summary` (current + a 2025-01 archive release) | labelled variants; old vs new release gives the temporal holdout | ~400 MB gz each; keep a filtered parquet (~50 MB) | NCBI FTP (`/pub/clinvar/tab_delimited/archive/`) | public domain (NCBI); cite |
| gnomAD v4 gene constraint (LOEUF, missense Z) | gene-level baseline features | ~50 MB | gnomAD downloads | open (check exact terms: ODbL vs CC0) |
| ProteinGym v1.3 clinical substitutions + model scores | ClinVar-derived labels with ~70 models' scores precomputed | ~0.9 GB | proteingym.org / AWS Open Data mirror | MIT (code + benchmark); check per-source terms |
| ProteinGym DMS substitutions (selected human assays only) | circularity-free anchor (per-protein Spearman) | pick ~40 human assays, <500 MB | proteingym.org | MIT; underlying assays mostly CC0/CC BY via MaveDB |
| MaveDB (SGE: BRCA1 Findlay 2018, others; MPRA saturation mutagenesis Kircher 2019) | splicing + regulatory functional effects | <200 MB for chosen sets | mavedb.org API / Zenodo dump (Feb 2026) | CC0 for most datasets; check each (some CC BY / CC BY-SA) |
| TraitGym (Mendelian + complex traits) | matched causal vs control noncoding variants, with precomputed features for CADD, GPN-MSA, Borzoi, Enformer, NT, Evo 2 | ~1–2 GB (download only needed feature files) | HF `songlab/TraitGym` | check (repo code MIT) |
| AlphaMissense hg38 predictions | missense scores (also inside ProteinGym) | ~640 MB gz; or skip if ProteinGym has it | Zenodo 10813168 / GCS | CC BY 4.0 per Zenodo v3 (earlier releases CC BY-NC-SA: confirm) |
| AlphaGenome API (+ Atlas portal) | regulatory/splice variant scores on demand | API, nothing stored in bulk | deepmind.google/science/alphagenome | **non-commercial**; outputs may not train other models or guide clinical decisions |
| SpliceAI precomputed (optional) | splice scores | per-variant; avoid the 30+ GB files | Illumina BaseSpace | **academic/non-commercial**; models CC BY-NC 4.0, code GPLv3 |
| hg38 `.2bit` | reference sequence for local models | ~830 MB | UCSC | free |

CAGI data are **not used**: most recent CAGI7 challenges need registration and a data use agreement,
so results could not go in a public repo. Public-data CAGI tasks (e.g. Annotate-All-Missense) are
fine to cite.

**Public-repo rule:** commit code, small derived label tables (ClinVar IDs + labels), and result
tables. Do **not** commit bulk AlphaGenome, SpliceAI or CADD score dumps (non-commercial /
no-redistribution terms); scripts re-fetch them. No per-person data is involved anywhere (all
sources are aggregate variant-level).

**Disk rule:** total working set under 4 GB. Download one source, filter to the variants needed,
write parquet, delete the raw file. Free disk before week 1 if it is under 8 GB.

## Models (what actually runs here)

| model | variant type | how we get scores | runs on this Mac? | licence |
|---|---|---|---|---|
| AlphaMissense | missense | precomputed | yes (lookup) | CC BY 4.0 (confirm) |
| ESM-2 (35M / 150M / 650M), ESM-1v | missense | local, wild-type-marginal scoring (one pass per protein) | yes; 650M ≈ 2.6 GB fp32, MPS/CPU | MIT |
| popEVE / EVE | missense | precomputed (ProtVar / UniProt / paper) | yes (lookup) | check |
| CADD v1.7 | all SNVs | TraitGym features + web API for small sets; no 80 GB file | yes (lookup) | free non-commercial |
| SpliceAI / OpenSpliceAI | splicing | local, small Keras / PyTorch models on hg38 windows | yes, CPU, a few thousand variants/hour | SpliceAI CC BY-NC 4.0 models; OpenSpliceAI: check |
| Enformer, Borzoi | regulatory | TraitGym precomputed; local PyTorch port only for small extra sets | slow on CPU (seconds per pass, 196–524 kb input); Flashzoi needs NVIDIA | Apache 2.0 (Calico); check each checkpoint |
| AlphaGenome | regulatory + splicing | API (and Atlas portal) | yes (API); weights need an H100 | non-commercial terms |
| Nucleotide Transformer v2 100M | regulatory | local zero-shot log-likelihood ratio | yes | CC BY-NC-SA 4.0 |
| Evo 2 | any | TraitGym precomputed features; optional NVIDIA hosted 7B/40B API | no (GPU-only, no CPU path) | Apache 2.0 (Arc); NIM terms separate |
| GPN-MSA, phyloP/phastCons | regulatory | TraitGym features / UCSC bigWig lookups | yes | MIT / free |

## Methods

**Q1 (missense, ClinVar).** Variants: missense SNVs, review status ≥1 star, no conflicts,
Pathogenic/Likely pathogenic vs Benign/Likely benign. Labels from ClinVar only.

| id | method | idea |
|---|---|---|
| B0 | random | sanity floor |
| B1 | gene prior | fraction pathogenic among *training-split* variants of the same gene (unseen gene → global rate) |
| B2 | gene constraint | gnomAD LOEUF + missense Z (no ClinVar labels at all) |
| B3 | substitution matrix | BLOSUM62 / Grantham distance |
| B4 | gene + substitution | logistic regression on B2 + B3 + amino-acid pair, trained with gene-grouped CV |
| M1 | ESM-2 (35M, 650M), ESM-1v | zero-shot log-likelihood ratio, run locally |
| M2 | AlphaMissense, EVE, popEVE, CADD, and ProteinGym's other precomputed models | lookup |
| M3 | stacked: M1/M2 score + B2 | does adding gene constraint still help? (shows how much gene info the model already carries) |

Supervised models that were trained on ClinVar (REVEL, ClinPred, etc.) are reported but flagged as
"type 1 circular"; the temporal holdout is their only fair test.

**Q2 (noncoding).** TraitGym's matched sets (9 controls per causal variant, matched on consequence,
distance to TSS, and for complex traits MAF/LD). Baselines: phyloP, phastCons, distance to TSS,
distance to nearest exon, CADD. Models: TraitGym's precomputed Enformer/Borzoi/NT/Evo 2/GPN-MSA
features, plus AlphaGenome API scores for every TraitGym variant (a few thousand calls). Zero-shot
scores, then logistic regression on features with **leave-one-chromosome-out** CV (TraitGym's
protocol). Ablation: AlphaGenome with vs without its conservation component; AlphaGenome vs phyloP on
the subset where they disagree. MPRA saturation mutagenesis (Kircher 2019 promoters/enhancers,
MaveDB): per-element Spearman of predicted vs measured effect, baseline = phyloP + position within
element.

**Q3 (splicing, stretch).** SGE sets in MaveDB plus ClinVar variants within 50 bp of exon
boundaries. Baseline: distance to nearest splice site, canonical GT/AG disruption flag, MaxEntScan
delta. Models: SpliceAI/OpenSpliceAI local, AlphaGenome splice outputs via API.

## Metrics

- **Global:** AUROC and AUPRC (ClinVar, TraitGym); Spearman (DMS, MPRA, SGE).
- **Within-gene AUROC:** mean AUROC over genes with ≥5 pathogenic and ≥5 benign test variants (the
  number that removes gene-level shortcuts). Also report the gene-prior baseline B1's global AUROC
  next to each model's: the gap is the honest headline.
- **Gene-disjoint AUROC:** for anything trained here, test genes never seen in training.
- **Calibration:** reliability within genes for the ClinGen evidence thresholds of AlphaMissense /
  REVEL-style cutoffs: does "strong pathogenic" mean the same precision in every gene?
- **Uncertainty:** 95% CIs by **cluster bootstrap over genes** (Q1, Q3), over **matched causal-variant
  sets / loci** (Q2), over **assays/elements** (DMS, MPRA). Paired bootstrap for model differences
  (same resampled genes for both models). 2,000 resamples.

## Leakage checks

- **Gene level:** gene-disjoint splits; paralogs grouped by HGNC gene group so a paralog cannot leak.
- **Temporal:** "new" variants = first classified in a ClinVar release later than each model's
  training data or publication (e.g. after 2025-01 for AlphaMissense/ESM/CADD v1.7; after mid-2025
  for AlphaGenome). Report the same metrics on this set.
- **Training-set overlap:** drop ClinVar variants that appear in a model's published training or
  tuning data where known (popEVE tuned on gnomAD/UKB frequencies; AlphaMissense used ClinVar for
  thresholds only).
- **Region level (noncoding):** leave-one-chromosome-out; check no MPRA element is in both train and
  test of any fitted model.
- **Allele-frequency shortcut:** benign ClinVar labels lean on gnomAD frequency, and several models
  use frequency in training. Report results after removing variants with gnomAD AF > 1e-4, which
  stops a model from winning just by recognising common variants.

## Experiments

| | what | output |
|---|---|---|
| E1 | Q1 on the current ClinVar missense set: B0–B4 vs M1–M3, global / within-gene / gene-disjoint | table: how much each model loses within genes, and whether the gene-prior baseline matches it globally |
| E2 | Q1 temporal holdout: variants new since 2025-01 (and since each model's date) | does the ranking from E1 hold on variants no model could have seen? |
| E3 | Q1 anchor: per-protein Spearman on ~40 human DMS assays for the same models | do DMS rankings agree with within-gene ClinVar rankings (tests Livesey & Marsh's claim)? |
| E4 | Q2: TraitGym + AlphaGenome API, baselines vs models, LOCO CV, conservation ablation; MPRA saturation sets | does any DNA model beat phyloP + distance, and does AlphaGenome's lead survive removing its conservation part? |
| E5 | Q3 splicing (stretch) | SpliceAI vs distance baseline on SGE + ClinVar splice-region |
| E6 | "knowing when wrong": does disagreement between models predict errors? | AUROC for flagging wrong calls; selective-prediction curve |

## Success criteria

- E1 reproduces ProteinGym's reported clinical AUROCs for AlphaMissense/ESM within CI (sanity check
  before trusting anything else).
- One results table per experiment with CIs and a plain sentence on what wins.
- Q1 answered with a number: the within-gene drop per model, and whether any model beats the
  gene-prior + substitution baseline within genes by a CI-clear margin.
- E4 adds AlphaGenome to TraitGym's comparison with LOCO CV; if it beats CADD/GPN-MSA, the
  conservation ablation says why.
- Optional: open a PR to TraitGym's leaderboard with AlphaGenome features (if the API terms allow
  sharing derived scores) and the gene-prior baseline to ProteinGym's clinical benchmark.
- README in the style of perturb-shift / openvitals: question, finding, how to reproduce.

## Timeline

| week | work |
|---|---|
| 1 | licences confirmed; free disk; ClinVar current + 2025-01 archive → filtered parquet; gnomAD constraint; ProteinGym clinical scores; B0–B4; reproduce ProteinGym AUROCs |
| 2 | ESM-2 local scoring (35M then 650M); popEVE/EVE lookups; E1 + E2 with gene bootstrap; E3 DMS anchor |
| 3 | AlphaGenome API key; TraitGym features; AlphaGenome scores for TraitGym + MPRA sets (batched, cached, resumable); E4 |
| 4 | E5 if time, E6; figures; README; optional leaderboard PRs |

## Risks

- **Disk (~10 GB free):** the biggest risk. Never download genome-wide score files (CADD 80 GB,
  SpliceAI 30+ GB, AlphaMissense all-isoforms 6 GB). Lookups and filtered parquet only. Clear space
  before week 1.
- **Slow/unstable internet:** all downloads resumable (`curl -C -`, HF `hf_hub_download` with
  resume); API calls cached to disk and restartable.
- **AlphaGenome API quotas / terms:** if quota is small, score only TraitGym Mendelian (~few thousand
  variants) and the MPRA elements. Terms forbid training other models on outputs: E4's logistic
  regression on AlphaGenome features is research use, but confirm before publishing fitted weights.
- **Licence ambiguity** (AlphaMissense NC vs CC BY, TraitGym data, popEVE, OpenSpliceAI): resolve in
  week 1; if unclear, use the data but don't redistribute it.
- **ClinVar archive coordinates and IDs drift between releases:** join on VariationID +
  GRCh38 position/allele, not on HGVS strings.
- **Too few variants per gene** for within-gene AUROC: restrict to genes meeting the ≥5/≥5 rule and
  report how many genes that leaves.
- **Evo 2 cannot run here:** use TraitGym's precomputed features; the hosted NVIDIA API is optional.
- **ESM-2 650M memory:** long proteins (>1,022 aa) need windowing; fall back to 150M if RAM is tight.

## References

- Grimm et al. 2015, circularity in VEP evaluation: https://doi.org/10.1002/humu.22768
- Rastogi et al. 2025, assessing predictors on new ClinVar/HGMD variants (CAGI6): https://link.springer.com/article/10.1007/s00439-025-02732-2
- Per-gene calibration heterogeneity (REVEL, BayesDel), 2024: https://pubmed.ncbi.nlm.nih.gov/39173626/
- Livesey & Marsh 2025, DMS correlation reflects clinical performance: https://pmc.ncbi.nlm.nih.gov/articles/pmid/40264194
- ProteinGym: https://github.com/OATML-Markslab/ProteinGym (MIT), https://proteingym.org
- MaveDB 2024 (Genome Biol 2025): https://link.springer.com/article/10.1186/s13059-025-03476-y ; CC0 dump: https://zenodo.org/records/18511521
- TraitGym: https://www.biorxiv.org/content/10.1101/2025.02.11.637758 ; data https://huggingface.co/datasets/songlab/TraitGym
- AlphaGenome: https://deepmind.google/science/alphagenome/ ; terms https://deepmind.google.com/science/alphagenome/terms ; weights https://github.com/google-deepmind/alphagenome_research
- AlphaGenome Atlas (Sept 2026): https://deepmind.google/blog/alphagenome-atlas-a-predictive-map-of-every-possible-dna-letter-change-in-the-human-genome/
- AlphaMissense predictions: https://zenodo.org/records/10813168
- popEVE (Nat Genet 2025): https://www.broadinstitute.org/news/new-ai-model-could-speed-rare-disease-diagnosis
- SpliceAI: https://github.com/illumina/SpliceAI ; OpenSpliceAI: https://github.com/Kuanhao-Chao/OpenSpliceAI
- Borzoi PyTorch port: https://github.com/johahi/borzoi-pytorch
- Nucleotide Transformer v2 100M: https://huggingface.co/InstaDeepAI/nucleotide-transformer-v2-100m-multi-species
- Evo 2 (BioNeMo): https://docs.nvidia.com/bionemo-framework/latest/models/evo2/
- CAGI7: https://genomeinterpretation.ccs.neu.edu/cagi7-challenge.html
