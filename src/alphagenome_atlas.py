"""Fetch AlphaGenome Atlas scores for TraitGym variants (precomputed; no model run).

Key: put ALPHAGENOME_API_KEY=... in variant-decoder/.env (gitignored). Never printed or logged.
  python src/alphagenome_atlas.py scorers          -> list available scorers (names + descriptions)
  python src/alphagenome_atlas.py fetch <scorer>.. -> data/alphagenome/<dataset>.parquet (per-variant max |score| and
                                                      the AVI score + components when present)
Terms: AlphaGenome outputs are non-commercial and may not train other models -> zero-shot evaluation only;
raw scores stay in data/ (gitignored) and are never published.
"""
import os, sys, pickle
import numpy as np, pandas as pd
from alphagenome.atlas import atlas
from alphagenome.data import genome

R = os.path.join(os.path.dirname(__file__), "..")
NAMES = ("ALPHAGENOME_API_KEY", "ALPHA_GENOME_API_KEY")
key = next((os.environ[n] for n in NAMES if os.environ.get(n)), None)
if not key and os.path.exists(f"{R}/.env"):
    for line in open(f"{R}/.env"):
        n, _, v = line.strip().partition("=")
        if n in NAMES and v.strip(): key = v.strip().strip('"').strip("'")
assert key, "API key missing: add ALPHAGENOME_API_KEY=... to .env"
client = atlas.create(key)

if sys.argv[1] == "scorers":
    for name, m in client.scorer_metadata().items():
        print(name, "|", str(m)[:300].replace("\n", " "))
    sys.exit()

scorers = sys.argv[2:] or ["AVI_SCORE", "AVI_SCORE_MODEL_FEATURES"]
os.makedirs(f"{R}/data/alphagenome", exist_ok=True)
SETS = {"mendelian_traits_matched_9": f"{R}/data/traitgym/mendelian_traits_matched_9/test.parquet",
        "complex_traits_matched_9": f"{R}/data/traitgym/complex_traits_matched_9/test.parquet",
        "mpra_kircher2019": f"{R}/data/mpra/mpra_snvs.parquet"}
for ds in (["mpra_kircher2019"] if sys.argv[1] == "mpra" else list(SETS)[:2]):
    t = pd.read_parquet(SETS[ds])
    cache = f"{R}/data/alphagenome/{ds}.pkl"
    done = pickle.load(open(cache, "rb")) if os.path.exists(cache) else {}
    todo = [i for i in range(len(t)) if i not in done]
    for start in range(0, len(todo), 500):          # chunks so progress survives a dropped connection
        idx = todo[start:start + 500]
        vs = [genome.Variant(chromosome=f"chr{t.chrom[i]}", position=int(t.pos[i]), reference_bases=t.ref[i],
                             alternate_bases=t.alt[i]) for i in idx]
        res = client.query_variants(vs, requested_scorers=scorers, progress_bar=False, max_workers=8)
        rows = {}
        for sc, ad in res.items():
            # results come back in a different order; match on obs.variant == str(Variant)
            names = list(ad.var.index) if ad.shape[1] > 1 else [sc]
            if sc == "AVI_SCORE_MODEL_FEATURES":
                names = client.scorer_metadata()[sc].track_metadata.name.tolist()
            X = np.asarray(ad.X, dtype=float)
            for vid, x in zip(ad.obs.variant.astype(str), X):
                rows.setdefault(vid, {}).update({(n if sc != "AVI_SCORE" else "AVI_SCORE"): float(val)
                                                 for n, val in zip(names, x)})
        for i, v in zip(idx, vs):
            done[i] = rows.get(str(v), {})
        pickle.dump(done, open(cache, "wb")); print(ds, len(done), "/", len(t), flush=True)
    pd.DataFrame.from_dict(done, orient="index").sort_index().to_parquet(f"{R}/data/alphagenome/{ds}.parquet")
