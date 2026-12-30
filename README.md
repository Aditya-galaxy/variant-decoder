# variant-decoder

**Is it the variant or the gene?** This project tests variant effect models (AlphaMissense, popEVE, ESM-2,
AlphaGenome, CADD, Evo 2, Borzoi and others) against baselines that know nothing about the variant itself.

## Findings

| question | baseline | best model | honest gap |
|---|---|---|---|
| ClinVar missense, new in the 2025-01 to 2026-12 window (AUROC) | gene prior from earlier labels: **0.925** variant-weighted, **0.860** gene-weighted | AlphaMissense 0.975 / 0.982 | **+0.05** variant-weighted, **+0.12** gene-weighted |
| TraitGym complex-trait noncoding variants (AUPRC) | phyloP-241m: **0.212** | AlphaGenome AVI 0.278 | **+0.066** |
| Kircher 2019 MPRA, 21 elements (mean Spearman) | phyloP-241m: **0.113** | AlphaGenome CAGE track 0.277 | **+0.164** |

- On the standard variant-weighted benchmark, a label-free gene prior reaches 0.925, within +0.05 of
  AlphaMissense. **That closeness is a property of how the benchmark weights genes, not of what the
  predictors know.** Score one variant per gene and the prior falls to 0.860 while AlphaMissense rises
  to 0.982, so the gap widens to +0.12. Capping variants per gene traces it continuously: the prior
  goes 0.837, 0.865, 0.893, 0.906, 0.914, 0.925 at caps of 1, 2, 5, 10, 20 and uncapped, while
  AlphaMissense stays flat. Genes with many new variants are genes with many old labels, which is
  where the prior is most confident, so its advantage is bought by the same ascertainment that put
  those variants in the test set. See `src/e2c_gene_weighted.py` and `results/e2c_gene_weighted.csv`.
- popEVE adds +0.02 variant-weighted. ESM-2 up to 150M is below the gene prior variant-weighted
  (0.877 against 0.925) but **above it gene-weighted** (0.884 against 0.860), so that ranking is a
  weighting artefact too.
- New ClinVar labels look easy because 79% cite computational predictors. There is no sign of circularity
  specific to AlphaMissense.
- Without training, no DNA model beats conservation on trait variants. Combining conservation with
  AlphaGenome's predictions (the AVI score) does. On reporter assays (MPRA), AlphaGenome's predictions win
  alone.
- TraitGym's Mendelian controls are all common variants, so allele frequency alone gets AUPRC 1.000 there.

Full write-up: [results/REPORT.md](results/REPORT.md). Weekly detail: [results/](results/).

## Reproduce

Python 3.12 venv with pandas, numpy, scipy, scikit-learn, pyarrow, requests, torch (MPS) + transformers
(ESM-2), alphagenome + anndata (Atlas client). The 8 GB RAM / ~10 GB disk budget held throughout.

```bash
python3.12 -m venv .venv && .venv/bin/pip install pandas numpy scipy scikit-learn pyarrow requests torch transformers alphagenome anndata
```

Put these in `data/raw/` (none is committed): ClinVar `variant_summary` 2026-12 and the 2025-01 archive (as
`variant_summary_2026-12.txt.gz`, `variant_summary_2025-01.txt.gz`), ClinVar `submission_summary.txt.gz`,
MANE v1.5 summary + RefSeq proteins, NCBI `LRG_RefSeqGene`, gnomAD v4.1 constraint TSV, the ProteinGym
clinical zips (into `data/pg/` as well), `AlphaMissense_hg38.tsv.gz`, and popEVE v1.1 GRCh38 (as
`popEVE_grch38.zip`). TraitGym test sets and feature files go under `data/traitgym/` (HF `songlab/TraitGym`).

| step | script | output |
|---|---|---|
| ProteinGym table, E1 | `build_pg.py`, `e1_pg.py` | `e1_pg*.csv` |
| ClinVar + AlphaMissense, E2 | `build_clinvar.py`, `e2_clinvar_am.py` | `e2_clinvar_am.csv` |
| gnomAD AF, popEVE, ESM-2 | `fetch_af.py`, `extract_popeve.py`, `esm_score.py facebook/esm2_t12_35M_UR50D` (and `t30_150M`) | data parquets |
| all models on one subset, E2b | `e2b_combined.py` | `e2b_combined.csv` |
| DMS anchor, E3 | `e3_dms_anchor.py`, `e3b_gene_level.py` | `e3*.csv` |
| label circularity, E4 | `build_evidence.py`, `e4_circularity.py` | `e4*.csv` |
| TraitGym zero-shot, E5 | `e5_traitgym.py` | `e5_traitgym.csv` |
| AlphaGenome on TraitGym, E6 | `alphagenome_atlas.py fetch`, `fetch_af_traitgym.py`, `e6_alphagenome.py` | `e6*.csv` |
| MPRA, E7 | `fetch_mpra.py`, `fetch_cadd_mpra.py`, `alphagenome_atlas.py mpra`, `e7_mpra.py` | `e7*.csv` |

AlphaGenome needs a free personal, non-commercial API key from https://alphagenome.google/api, saved in
`.env` as `ALPHAGENOME_API_KEY=...` (gitignored; never share it).

## Data, licences, terms

Only code and aggregate metrics are in this repo. Per-variant scores stay in `data/` (gitignored).

- ClinVar: NCBI, public. gnomAD: open. TraitGym: MIT. MaveDB Kircher 2019: CC0. ProteinGym: MIT (its
  clinical model scores come from dbNSFP 4.4a, academic use). CADD: free for non-commercial use.
- AlphaMissense (licence stated inconsistently) and popEVE (no data licence stated): used locally only.
- AlphaGenome outputs summarised in `results/` are used subject to the
  [AlphaGenome Output Terms of Use](https://deepmind.google.com/science/alphagenome/output-terms): only
  aggregate metrics are reported, nothing is trained on them, and none of this is for clinical use.
  See [results/LEGALLY_BINDING_TERMS_OF_USE.txt](results/LEGALLY_BINDING_TERMS_OF_USE.txt).

The code is MIT licensed (see [LICENSE](LICENSE)). The MIT licence does not cover results derived from AlphaGenome,
which stay under the terms above.

Research only. Nothing here is medical advice or a clinical tool.
