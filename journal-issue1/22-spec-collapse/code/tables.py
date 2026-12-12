"""Markdown tables for the manuscript -> results/tables_md.json, and CSV copies."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent
R = HERE.parent / "results"
sys.path.insert(0, str(HERE)); sys.dont_write_bytecode = True
from rules import LABELS


def md(head, rows):
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


T = {}
# Table 1: corpus
runs = [("old", "Shipped loader, 595 files"), ("primary", "Corrected inputs, one analysis per review"),
        ("primary_nofloor", "Corrected, HKSJ without floor"), ("all", "Corrected, random 1,500 analyses")]
tabs = {m: pd.read_csv(R / f"table_rules_{m}.csv").set_index("rule") for m, _ in runs}
rows = []
order = ["ref_wald", "ref_hksj", "median_spec", "pct50", "pct95", "any_sig", "any_bonf", "naive_iv", "sdma", "wl"]
for r in order:
    row = [LABELS[r]]
    for m, _ in runs:
        t = tabs[m].loc[r]
        row.append(f"{int(t.robust_n):,} ({t.pct:.1f})")
    rows.append(row)
ns = ["n"] + [f"{int(tabs[m].n.iloc[0]):,}" for m, _ in runs]
T["T1"] = ("**Table 1.** Reviews or analyses called robust, n (%), by rule and input. Rules 1-2 and 8-10 give an interval; "
           "\"robust\" means the 95% interval excludes zero.\n\n"
           + md(["Rule"] + [l for _, l in runs], rows + [ns]))

# Table 2: sim S1 coverage, mu = 0
cells = pd.DataFrame([json.loads(l) for l in open(R / "sim_cells.jsonl", encoding="utf-8")])
meths = ["ref_wald", "ref_hksj", "median_spec", "sdma", "wl", "naive_iv"]
def one(scen, mu, tau2, k):
    r = cells[(cells.scen == scen) & (cells.mu == mu) & (np.isclose(cells.tau2, tau2)) & (cells.k == k)]
    return r.iloc[0]
rows = []
for t2 in [0.0, 0.02, 0.10]:
    for k in [3, 5, 10, 20, 40]:
        c = one("S1", 0.0, t2, k)
        rows.append([f"{t2:g}", k] + [f"{100 * c['coverage'][m]:.1f}" for m in meths]
                    + [f"{c['width']['wl'] / c['width']['ref_hksj']:.2f}"])
T["T2"] = ("**Table 3.** Coverage (%) of the true mean by a nominal 95% interval, clean scenario (S1), true mean 0, "
           "1,000 replications per row (Monte Carlo SE about 0.7 points at 95%). Last column: mean width of the "
           "weighted-likelihood interval divided by that of the reference-HKSJ interval.\n\n"
           + md(["tau2", "k", "Ref Wald", "Ref HKSJ", "Median limits", "Single-dataset", "Weighted likelihood",
                 "IV pool", "Width WL/HKSJ"], rows))

# Table 3: scenarios at tau2 = 0.02, k = 10 and 40: coverage and rate excluding zero (mu=0), power (mu=0.2)
rows = []
for sc, nm in [("S1", "Clean"), ("S2", "Outliers"), ("S3", "Selective reporting")]:
    for k in [10, 40]:
        c0, c2 = one(sc, 0.0, 0.02, k), one(sc, 0.2, 0.02, k)
        for m in ["ref_wald", "ref_hksj", "median_spec", "sdma", "wl", "naive_iv"]:
            rows.append([nm, k, LABELS[m], f"{100 * c0['coverage'][m]:.1f}", f"{100 * c0['excl0'][m]:.1f}",
                         f"{100 * c2['excl0'][m]:.1f}"])
        for m in ["pct50", "pct95", "any_sig"]:
            rows.append([nm, k, LABELS[m], "-", f"{100 * c0['excl0'][m]:.1f}", f"{100 * c2['excl0'][m]:.1f}"])
T["T3"] = ("**Table 4.** Scenarios at between-study variance 0.02. Coverage of the true mean when it is 0; percentage "
           "called robust when the true mean is 0 (error rate) and 0.2 (power; 500 replications). The target "
           "in the selective-reporting scenario is the mean before selection.\n\n"
           + md(["Scenario", "k", "Rule", "Coverage, mean 0 (%)", "Robust, mean 0 (%)", "Robust, mean 0.2 (%)"], rows))

# Table 4: validation
v = json.load(open(R / "metafor_comparison.json"))
rows = []
for e in ["DL", "REML", "PM"]:
    d = v[e]
    rows.append([e, d["n"], f"{d['d_tau2']:.2g}", f"{d['d_mu']:.2g}", f"{d['d_wald']:.2g}", f"{d['d_knha']:.2g}",
                 f"{d['d_adhoc']:.2g}"])
tf = v["trimfill"]
T["T4"] = ("**Table 2.** Engine against metafor 5.0.1 (R 4.6.0) on 60 random corpus analyses and dat.bcg (61 sets): largest "
           "absolute difference in the estimate and interval limits, as a fraction of the interval half-width "
           "(tau2: relative difference, or absolute where metafor gives about zero). "
           f"Trim-and-fill (L0, REML; 60 sets, one set not fitted by metafor): number of imputed studies equal in {tf['k0_equal']} of {tf['n']} sets "
           f"({tf['n_k0_metafor_gt0']} with at least one imputed); largest difference in the filled estimate "
           f"{tf['max_mu_diff']:.3f}.\n\n"
           + md(["tau2 estimator", "Sets", "tau2", "Estimate", "Wald limits", "HKSJ limits (no floor)",
                 "HKSJ limits (floor)"], rows))
json.dump(T, open(R / "tables_md.json", "w"), indent=1)
print({k: len(v) for k, v in T.items()})
