"""gnomAD v2.1.1 allele frequencies (exome + genome) for ClinVar missense SNVs via MyVariant.info batch API.
Absent from gnomAD -> af = 0. Resumable: batches cached in data/af_cache/."""
import os, json, time, requests
import pandas as pd

R = os.path.join(os.path.dirname(__file__), "..")
cv = pd.read_parquet(f"{R}/data/clinvar_missense.parquet")
ids = ("chr" + cv.chrom.astype(str) + ":g." + cv.pos.astype(int).astype(str) + cv.ref + ">" + cv.alt).tolist()
os.makedirs(f"{R}/data/af_cache", exist_ok=True)
B = 1000
for i in range(0, len(ids), B):
    fn = f"{R}/data/af_cache/{i // B:04d}.json"
    if os.path.exists(fn):
        continue
    for attempt in range(8):
        try:
            r = requests.post("https://myvariant.info/v1/variant?assembly=hg38", timeout=120,
                              data={"ids": ",".join(ids[i:i + B]), "fields": "gnomad_exome.af.af,gnomad_genome.af.af"})
            r.raise_for_status()
            out = {d["query"]: [d.get("gnomad_exome", {}).get("af", {}).get("af"),
                                d.get("gnomad_genome", {}).get("af", {}).get("af")] for d in r.json()}
            json.dump(out, open(fn, "w")); break
        except Exception as e:
            print("retry", i, e, flush=True); time.sleep(10 * (attempt + 1))
    time.sleep(0.5)
af = {}
for f in sorted(os.listdir(f"{R}/data/af_cache")):
    af.update(json.load(open(f"{R}/data/af_cache/{f}")))
def mx(v):
    v = [x for x in (v or []) if isinstance(x, (int, float))]
    return max(v) if v else 0.0
cv["gnomad_af"] = [mx(af.get(k)) for k in ids]
cv[["VariationID", "gnomad_af"]].to_parquet(f"{R}/data/clinvar_af.parquet", index=False)
print("done", len(af), "AF>1e-4:", (cv.gnomad_af > 1e-4).mean().round(3),
      "benign AF>1e-4:", (cv[cv.y == 0].gnomad_af > 1e-4).mean().round(3))
