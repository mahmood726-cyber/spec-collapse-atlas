"""Part C: engine vs metafor (reference values in results/metafor_reference.csv)."""
import json, sys, math
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); sys.dont_write_bytecode = True
from spec_collapse import engine
from scipy import stats
import os
if not os.path.isdir(os.environ.get("SPEC_COLLAPSE_WORK", "")):
    sys.exit("Set SPEC_COLLAPSE_WORK to the folder written by extract.py --work (study-level data are not distributed).")
W = Path(os.environ["SPEC_COLLAPSE_WORK"]); R = HERE.parent / "results"
ref = pd.read_csv(R / "metafor_reference.csv")
st = pd.read_csv(W / "study_effects.csv")
import importlib
BCG = None
def data(i):
    if i == "dat.bcg":
        d = pd.read_csv(W / "bcg_yv.csv"); return list(d.y), list(d.v)
    d = st[st.ma_id == i]; return list(d.y), list(d.v)
rows = []
for (i, est), g in ref.groupby(["id", "est"]):
    y, v = data(i)
    r = g.iloc[0]
    if est.startswith("TF_"):
        continue
    t2 = engine.TAU2_ESTIMATORS[est](y, v)
    mu, vw, _, _ = engine.re_pool(y, v, t2)
    lo_w, hi_w, _ = engine.ci_wald(mu, vw)
    engine.FLOOR = False; lo_k, hi_k, _ = engine.ci_hksj(y, v, mu, t2)
    engine.FLOOR = True; lo_a, hi_a, _ = engine.ci_hksj(y, v, mu, t2)
    # metafor "adhoc": floors the scale at 1 and uses the t quantile
    hw = max((r.wald_hi - r.wald_lo) / 2, 1e-12)
    rows.append(dict(id=i, est=est, k=int(r.k), d_tau2=abs(t2 - r.tau2) / max(abs(r.tau2), 1e-8) if r.tau2 > 1e-8 else abs(t2 - r.tau2),
        d_mu=abs(mu - r.mu) / hw, d_wald=max(abs(lo_w - r.wald_lo), abs(hi_w - r.wald_hi)) / hw,
        d_knha=max(abs(lo_k - r.knha_lo), abs(hi_k - r.knha_hi)) / hw, d_adhoc=max(abs(lo_a - r.adhoc_lo), abs(hi_a - r.adhoc_hi)) / hw))
tf = []
for i, g in ref[ref.est.str.startswith("TF_")].groupby("id"):
    y, v = data(i)
    t2 = engine.tau2_reml(y, v); th = engine.re_pool(y, v, t2)[0]
    d = np.array(y) - th
    side_engine = "right" if (d > 0).sum() > (d < 0).sum() else "left"
    mside = "left" if side_engine == "right" else "right"      # engine trims the right tail and fills the left
    yf, vf = engine.trim_and_fill(y, v, engine.tau2_reml)
    k0 = len(yf) - len(y); t2f = engine.tau2_reml(yf, vf); muf = engine.re_pool(yf, vf, t2f)[0]
    r = g[g.est == "TF_" + mside].iloc[0]
    tf.append(dict(id=i, k=len(y), side_metafor_equiv=mside, k0_metafor=int(r.knha_lo), k0_py=k0, mu_metafor=r.mu, mu_py=muf,
                   mu_diff=abs(muf - r.mu)))
tf = pd.DataFrame(tf); tf.to_csv(R / "metafor_trimfill_comparison.csv", index=False)
df = pd.DataFrame(rows); df.to_csv(R / "metafor_comparison.csv", index=False)
m = df[df.est != "TF_L0_REML"]
summ = {"n_rows": int(len(m)), "n_sets": int(m.id.nunique())}
for e in ["REML", "DL", "PM"]:
    s = m[m.est == e]
    summ[e] = {"n": int(len(s)), **{c: float(s[c].max()) for c in ["d_tau2", "d_mu", "d_wald", "d_knha", "d_adhoc"]},
               "n_over_1e-6": int((s[["d_mu", "d_wald", "d_knha", "d_adhoc"]].max(axis=1) > 1e-6).sum())}
summ["trimfill"] = {"n": int(len(tf)), "k0_equal": int((tf.k0_metafor == tf.k0_py).sum()),
                    "mu_equal_1e-6": int((tf.mu_diff < 1e-6).sum()), "max_mu_diff": float(tf.mu_diff.max()),
                    "n_k0_metafor_gt0": int((tf.k0_metafor > 0).sum())}
json.dump(summ, open(R / "metafor_comparison.json", "w"), indent=1); print(json.dumps(summ, indent=1))
bad = m[(m[["d_mu", "d_wald", "d_knha", "d_adhoc"]].max(axis=1) > 1e-6)]
print(bad.to_string()[:3000])
