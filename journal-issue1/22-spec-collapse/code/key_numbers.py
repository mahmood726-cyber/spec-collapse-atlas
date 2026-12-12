"""Numbers quoted in the text that are not in a table -> results/key_numbers.json"""
import json, numpy as np, pandas as pd
from pathlib import Path
R = Path(__file__).resolve().parent.parent / "results"
L = lambda m: pd.DataFrame([json.loads(l) for l in open(R / f"corpus_{m}.jsonl")])
K = {}
p = L("primary"); n = len(p)
K["primary_n"] = n
K["naive_not_wl"] = int((p.naive_iv_robust & ~p.wl_robust).sum())
K["naive_not_ref_hksj"] = int((p.naive_iv_robust & ~p.ref_hksj_robust).sum())
K["naive_not_ref_wald"] = int((p.naive_iv_robust & ~p.ref_wald_robust).sum())
K["naive_not_pct95"] = int((p.naive_iv_robust & ~p.pct95_robust).sum())
K["wl_not_ref_wald"] = int((p.wl_robust & ~p.ref_wald_robust).sum())
K["ref_wald_not_wl"] = int((p.ref_wald_robust & ~p.wl_robust).sum())
K["pct95_not_wl"] = int((p.pct95_robust & ~p.wl_robust).sum())
K["wl_not_pct95"] = int((p.wl_robust & ~p.pct95_robust).sum())
K["median_k"] = float(p.k.median()); K["iqr_k"] = [float(p.k.quantile(.25)), float(p.k.quantile(.75))]
K["median_nspecs"] = float(p.n_specs.median())
K["median_width_naive_vs_ref"] = float(p.naive_iv_wr.median()); K["median_width_wl_vs_ref"] = float(p.wl_wr.median())
K["median_width_wl_vs_naive"] = float((p.wl_wr / p.naive_iv_wr).median())
K["dtype"] = p.dtype.value_counts().to_dict(); K["ratio_scale"] = int(p.ratio.sum())
K["k_lt5"] = int((p.k < 5).sum())
# by k stratum: share WL differs from ref_hksj
for lab, m in [("k3_4", (p.k <= 4)), ("k5_9", (p.k.between(5, 9))), ("k10p", (p.k >= 10))]:
    q = p[m]; K["strata_" + lab] = {"n": int(len(q)), "wl_robust": int(q.wl_robust.sum()), "ref_hksj_robust": int(q.ref_hksj_robust.sum()),
        "ref_wald_robust": int(q.ref_wald_robust.sum()), "naive": int(q.naive_iv_robust.sum()),
        "wl_ref_hksj_disagree": int((q.wl_robust != q.ref_hksj_robust).sum())}
o = L("old"); K["old_naive_not_wl"] = int((o.naive_iv_robust & ~o.wl_robust).sum())
K["old_median_width_ratio_vs_shipped_def"] = None
c = pd.DataFrame([json.loads(l) for l in open(R / "sim_cells.jsonl")])
m0 = c[c.mu == 0]
for sc in ["S1", "S2", "S3"]:
    d = m0[m0.scen == sc]
    K["sim_" + sc] = {"mean_cov": {r: float(np.mean([x[r] for x in d.coverage])) for r in ["ref_wald", "ref_hksj", "median_spec", "sdma", "wl", "naive_iv"]},
                      "mean_wl_minus_hksj": float(np.mean([x["wl"] - x["ref_hksj"] for x in d.coverage])),
                      "max_abs_wl_minus_hksj": float(np.max(np.abs([x["wl"] - x["ref_hksj"] for x in d.coverage]))),
                      "naive_cov_range": [float(min(x["naive_iv"] for x in d.coverage)), float(max(x["naive_iv"] for x in d.coverage))],
                      "naive_excl0_range": [float(min(x["naive_iv"] for x in d.excl0)), float(max(x["naive_iv"] for x in d.excl0))],
                      "wl_excl0_range": [float(min(x["wl"] for x in d.excl0)), float(max(x["wl"] for x in d.excl0))],
                      "hksj_excl0_range": [float(min(x["ref_hksj"] for x in d.excl0)), float(max(x["ref_hksj"] for x in d.excl0))],
                      "pct95_excl0_range": [float(min(x["pct95"] for x in d.excl0)), float(max(x["pct95"] for x in d.excl0))],
                      "anysig_excl0_range": [float(min(x["any_sig"] for x in d.excl0)), float(max(x["any_sig"] for x in d.excl0))],
                      "wl_cov_min": float(min(x["wl"] for x in d.coverage)), "hksj_cov_min": float(min(x["ref_hksj"] for x in d.coverage))}
K["sim_nominal_cells_wl_ge_0.93_S1"] = int(sum(x["wl"] >= .93 for x in m0[m0.scen == "S1"].coverage))
# power S1 tau2=0.02 k=10 and 40
for k in (10, 40):
    r = c[(c.scen == "S1") & (c.mu == 0.2) & (np.isclose(c.tau2, .02)) & (c.k == k)].iloc[0]
    K[f"power_S1_t002_k{k}"] = r.excl0
json.dump(K, open(R / "key_numbers.json", "w"), indent=1); print(json.dumps(K, indent=1))
