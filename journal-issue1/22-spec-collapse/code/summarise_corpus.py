"""Summaries of corpus runs -> results/corpus_summary.json (+ tables as CSV)."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); sys.dont_write_bytecode = True
from rules import RULES, LABELS
R = HERE.parent / "results"
rng = np.random.default_rng(20261209)

def load(m): return pd.DataFrame([json.loads(l) for l in open(R / f"corpus_{m}.jsonl", encoding="utf-8")])

def boot_ci(flags, clusters, B=2000):
    """cluster bootstrap (resample reviews) of a percentage"""
    f = pd.Series(flags.values, index=clusters.values)
    g = f.groupby(level=0).agg(["sum", "count"])
    s, c = g["sum"].values, g["count"].values
    n = len(g); out = []
    for _ in range(B):
        i = rng.integers(0, n, n); out.append(100 * s[i].sum() / c[i].sum())
    return float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))

summ = {}
tabs = {}
for m in ["old", "primary", "primary_nofloor", "all"]:
    d = load(m); d = d[d.get("error").isna()] if "error" in d else d
    n = len(d); rows = []
    for r in RULES:
        fl = d[r + "_robust"].astype(bool)
        lo, hi = boot_ci(fl, d["review"])
        wr = d.get(r + "_wr")
        rows.append({"rule": r, "label": LABELS[r], "robust_n": int(fl.sum()), "n": n, "pct": 100 * fl.mean(),
                     "ci_lo": lo, "ci_hi": hi,
                     "median_width_vs_ref": float(np.nanmedian(wr)) if wr is not None else np.nan})
    t = pd.DataFrame(rows); tabs[m] = t
    wl = d["wl_robust"].astype(bool); nv = d["naive_iv_robust"].astype(bool)
    ref = d["ref_hksj_robust"].astype(bool); rw = d["ref_wald_robust"].astype(bool)
    summ[m] = {"n": n, "reviews": int(d.review.nunique()),
               "naive_robust_wl_not": int((nv & ~wl).sum()), "wl_robust_naive_not": int((wl & ~nv).sum()),
               "wl_vs_ref_hksj_disagree": int((wl != ref).sum()), "wl_robust_ref_hksj_not": int((wl & ~ref).sum()),
               "ref_hksj_robust_wl_not": int((ref & ~wl).sum()),
               "ref_wald_robust_wl_not": int((rw & ~wl).sum()),
               "pct_sig_median": float(d.pct_sig.median())}
    t.to_csv(R / f"table_rules_{m}.csv", index=False)
# old vs corrected primary
o, p = load("old"), load("primary")
o["rv"] = o["review"].str.split("_").str[0]
summ["old_vs_new"] = {"old_n": len(o), "old_unique_reviews": int(o.rv.nunique()),
                      "new_n": len(p), "reviews_in_both": int(len(set(o.rv) & set(p.review))),
                      "only_old": int(len(set(o.rv) - set(p.review))), "only_new": int(len(set(p.review) - set(o.rv)))}
# same-review comparison
oo = o.drop_duplicates("rv", keep="last").set_index("rv"); pp = p.set_index("review")
both = oo.index.intersection(pp.index)
same_analysis = [(oo.loc[i, "k"] == pp.loc[i, "k"]) for i in both]
summ["old_vs_new"]["same_k_primary"] = int(sum(same_analysis))
summ["old_vs_new"]["wl_verdict_agree"] = int((oo.loc[both, "wl_robust"] == pp.loc[both, "wl_robust"]).sum())
summ["old_vs_new"]["naive_verdict_agree"] = int((oo.loc[both, "naive_iv_robust"] == pp.loc[both, "naive_iv_robust"]).sum())
summ["old_vs_new"]["old_scale_counts"] = o["scale"].value_counts().to_dict()
summ["old_vs_new"]["new_dtype_counts"] = p["dtype"].value_counts().to_dict()
summ["old_vs_new"]["new_ratio_counts"] = p["ratio"].value_counts().astype(int).to_dict()
# old 'ratio' scale but corrected measure is difference (misclassification)
mis = [(oo.loc[i, "scale"] == "ratio") != bool(pp.loc[i, "ratio"]) for i in both]
summ["old_vs_new"]["scale_mismatch"] = int(sum(mis))
json.dump(summ, open(R / "corpus_summary.json", "w"), indent=1)
print(json.dumps(summ, indent=1))
for m in tabs: print(m); print(tabs[m][["rule", "robust_n", "n", "pct", "ci_lo", "ci_hi", "median_width_vs_ref"]].round(2).to_string())
