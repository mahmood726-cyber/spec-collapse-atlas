"""Comparator rules computed from one list of specifications (output of enumerate_specs).

Every rule returns dict(lo, hi, robust) except the pure decision rules (lo = hi = nan).
"""
import math, sys
from pathlib import Path
import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.dont_write_bytecode = True
from spec_collapse.aggregators import naive_ivre_pool, weighted_likelihood


def _iv(lo, hi):
    return bool(lo > 0 or hi < 0)


def pick(specs, estimator="REML", ci="Wald", outlier="keep_all", pb="raw"):
    for s in specs:
        if (s["estimator"], s["ci_method"], s["outlier"], s["pub_bias"]) == (estimator, ci, outlier, pb):
            return s
    return None


def all_rules(specs, any_bonf=None):
    """specs: list of Spec. any_bonf: optional bool, any spec significant at Bonferroni level."""
    out = {}
    r1 = pick(specs, "REML", "Wald")
    r2 = pick(specs, "REML", "HKSJ")
    out["ref_wald"] = (r1["ci_low"], r1["ci_high"])
    out["ref_hksj"] = (r2["ci_low"], r2["ci_high"])
    th = np.array([s["theta"] for s in specs])
    lo = np.array([s["ci_low"] for s in specs])
    hi = np.array([s["ci_high"] for s in specs])
    out["median_spec"] = (float(np.median(lo)), float(np.median(hi)))
    iv = naive_ivre_pool(specs)
    out["naive_iv"] = (iv["ci_low"], iv["ci_high"])
    v = np.array([s["var"] for s in specs])
    var_sd = len(v) / float(np.sum(1.0 / v))          # Bartos et al., equal weights, common-effect form
    mu_sd = float(np.sum(th / v) / np.sum(1.0 / v))
    h = stats.norm.ppf(0.975) * math.sqrt(var_sd)
    out["sdma"] = (mu_sd - h, mu_sd + h)
    wl = weighted_likelihood(specs)
    out["wl"] = (wl["ci_low"], wl["ci_high"])
    res = {k: dict(lo=a, hi=b, robust=_iv(a, b)) for k, (a, b) in out.items()}
    sig = np.array([s["significant"] for s in specs])
    res["pct50"] = dict(lo=float("nan"), hi=float("nan"), robust=bool(sig.mean() >= 0.5))
    res["pct95"] = dict(lo=float("nan"), hi=float("nan"), robust=bool(sig.mean() >= 0.95))
    res["any_sig"] = dict(lo=float("nan"), hi=float("nan"), robust=bool(sig.any()))
    if any_bonf is not None:
        res["any_bonf"] = dict(lo=float("nan"), hi=float("nan"), robust=bool(any_bonf))
    return res


RULES = ["ref_wald", "ref_hksj", "median_spec", "pct50", "pct95", "any_sig", "any_bonf",
         "naive_iv", "sdma", "wl"]
LABELS = {
    "ref_wald": "Reference specification (REML, Wald)",
    "ref_hksj": "Reference specification (REML, HKSJ with floor)",
    "median_spec": "Median of specification limits",
    "pct50": ">= 50% of specifications significant",
    "pct95": ">= 95% of specifications significant",
    "any_sig": "Any specification significant (unadjusted)",
    "any_bonf": "Any specification significant (Bonferroni, 36)",
    "naive_iv": "Inverse-variance pool of specifications",
    "sdma": "Single-dataset meta-analysis (equal weights)",
    "wl": "Weighted-likelihood mixture",
}
