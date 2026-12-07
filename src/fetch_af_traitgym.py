"""gnomAD v2.1.1 AF (genome + exome, max; absent = 0) for TraitGym variants via MyVariant.info. Resumable."""
import os, json, time, requests
import pandas as pd
R = os.path.join(os.path.dirname(__file__), "..")
os.makedirs(f"{R}/data/af_cache_tg", exist_ok=True)
for ds in ["mendelian_traits_matched_9", "complex_traits_matched_9"]:
    t = pd.read_parquet(f"{R}/data/traitgym/{ds}/test.parquet")
    ids = ("chr" + t.chrom.astype(str) + ":g." + t.pos.astype(str) + t.ref + ">" + t.alt).tolist()
    af = {}
    for i in range(0, len(ids), 1000):
        fn = f"{R}/data/af_cache_tg/{ds}_{i // 1000:03d}.json"
        if not os.path.exists(fn):
            for attempt in range(8):
                try:
                    r = requests.post("https://myvariant.info/v1/variant?assembly=hg38", timeout=120,
                                      data={"ids": ",".join(ids[i:i + 1000]), "fields": "gnomad_exome.af.af,gnomad_genome.af.af"})
                    r.raise_for_status()
                    json.dump({d["query"]: [d.get("gnomad_exome", {}).get("af", {}).get("af"),
                                            d.get("gnomad_genome", {}).get("af", {}).get("af")] for d in r.json()}, open(fn, "w"))
                    break
                except Exception as e:
                    print("retry", i, e, flush=True); time.sleep(10 * (attempt + 1))
        af.update(json.load(open(fn)))
    mx = lambda v: max([x for x in (v or []) if isinstance(x, (int, float))], default=0.0)
    t["gnomad_af"] = [mx(af.get(k)) for k in ids]
    t[["chrom", "pos", "ref", "alt", "gnomad_af"]].to_parquet(f"{R}/data/traitgym/{ds}/gnomad_af.parquet", index=False)
    print(ds, t.groupby("label").gnomad_af.describe(percentiles=[.1, .5, .9]).round(4).to_string(), flush=True)
