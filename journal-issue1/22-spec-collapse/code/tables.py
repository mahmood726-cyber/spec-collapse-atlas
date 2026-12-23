"""Markdown tables for the manuscript -> results/tables_md.json, and CSV copies."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent
R = HERE.parent / "results"
sys.path.insert(0, str(HERE)); sys.dont_write_bytecode = True
from rules import LABELS
LABELS = {**LABELS, "wl": "Mixture interval"}  # display name; rules.py is left as hashed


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
T["T1"] = ("**Table 1.** Reviews or analyses called robust, n (%), by rule and input. Rules 1-3 and 8-10 give an interval; "
           "\"robust\" means the 95% interval excludes zero. The third column has 460 reviews because the engine failed with a division by zero in three of the 463 reviews when the floor was off.\n\n"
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
           "mixture interval divided by that of the reference-HKSJ interval.\n\n"
           + md(["tau2", "k", "Ref Wald", "Ref HKSJ", "Median limits", "Single-dataset", "Mixture interval",
                 "IV pool", "Width mixture/HKSJ"], rows))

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
           "in the selective-reporting scenario is the mean before selection. Monte Carlo SE of a power figure near 55% with 500 "
           "replications is about 2.2 points, so differences of a few points in the last column are within noise.\n\n"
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
# Table 5: post hoc ablation (results/ablation_cells.jsonl)
ab = sorted((json.loads(l) for l in open(R / "ablation_cells.jsonl", encoding="utf-8")), key=lambda r: (r["scen"], r["tau2"], r["k"]))
AB = ["mix_all", "mix_hksj", "mix_wald", "mix_all_norm", "ref_hksj", "ref_wald"]
rows = [[r["scen"], f"{r['tau2']:g}", r["k"]] + [f"{100 * r['coverage'][m]:.1f}" for m in AB] for r in ab]
T["T5"] = ("**Table 5.** Post hoc ablation, true mean 0, 500 replications per row (the first 500 replications of the "
           "main run's data sets; Monte Carlo SE about 1 point at 95%, 1.8 points at 80%). Coverage (%) of the true mean. "
           "Mixture of all specifications (t components); mixture of the floored Hartung-Knapp specifications only; "
           "mixture of the Wald specifications only (t components); mixture of all specifications with normal components; "
           "one analysis with a floored Hartung-Knapp interval; one analysis with a Wald interval.\n\n"
           + md(["Scenario", "tau2", "k", "Mixture, all", "Mixture, HKSJ only", "Mixture, Wald only",
                 "Mixture, normal components", "Ref HKSJ (one analysis)", "Ref Wald (one analysis)"], rows))
json.dump(T, open(R / "tables_md.json", "w"), indent=1)
print({k: len(v) for k, v in T.items()})

# ---- Added 23 December 2026 (post hoc checks after review): Tables 6-8 and CSV copies
def _jl(name):
    seen, out = set(), []
    for l in open(R / name, encoding="utf-8"):
        if l.strip():
            r = json.loads(l)
            if r["idx"] not in seen:
                seen.add(r["idx"]); out.append(r)
    return out

# Table 6: paired Monte Carlo SE, mixture minus reference HKSJ (all 90 cells in the CSV; clean mean-0 cells in the table)
pr = sorted(_jl("paired_se_cells.jsonl"), key=lambda r: r["idx"])
pd.DataFrame([{k: v for k, v in r.items()} for r in pr]).to_csv(R / "table_paired_se_all.csv", index=False)
rows = []
for r in pr:
    if r["scen"] == "S1" and r["mu"] == 0.0:
        rows.append([f"{r['tau2']:g}", r["k"], f"{100 * r['cov_wl']:.1f}", f"{100 * r['cov_hksj']:.1f}",
                     f"{100 * r['d_cov']:+.1f}", f"{100 * r['se_d_cov']:.2f}"])
T["T6"] = ("**Table 6.** Paired Monte Carlo error for the difference in coverage between the mixture interval and the reference "
           "HKSJ interval, clean scenario, true mean 0, 1,000 replications (post hoc; the same data sets as Table 3). "
           "Difference = mixture minus reference HKSJ, in percentage points; SE = standard deviation of the per-replication "
           "difference divided by the square root of the number of replications. All 90 cells are in the supplementary file.\n\n"
           + md(["tau2", "k", "Mixture coverage (%)", "Ref HKSJ coverage (%)", "Difference (points)", "Paired SE (points)"], rows))

# Table 7: effect of the HKSJ floor in simulation (post hoc)
fl = sorted(_jl("floor_cells.jsonl"), key=lambda r: (r["scen"], r["mu"], r["tau2"], r["k"]))
rows = []
for r in fl:
    rows.append([r["scen"], f"{r['mu']:g}", f"{r['tau2']:g}", r["k"], f"{100 * r['floor_binds']:.0f}",
                 f"{100 * r['on']['ref_hksj']['cov']:.1f} / {100 * r['off']['ref_hksj']['cov']:.1f}",
                 f"{100 * r['on']['mix_all']['cov']:.1f} / {100 * r['off']['mix_all']['cov']:.1f}",
                 f"{100 * r['on']['ref_hksj']['exc']:.1f} / {100 * r['off']['ref_hksj']['exc']:.1f}",
                 f"{100 * r['on']['mix_all']['exc']:.1f} / {100 * r['off']['mix_all']['exc']:.1f}"])
T["T7"] = ("**Table 7.** Simulated effect of the Hartung-Knapp floor (post hoc), 500 replications per row (the first 500 "
           "replications of the main run's data sets). Each pair is floor on / floor off. \"Floor binds\" is the percentage of "
           "replications in which switching the floor off changed the reference HKSJ interval. Coverage of the true mean and "
           "percentage excluding zero (an error rate when the true mean is 0, power when it is 0.2), for the reference HKSJ "
           "analysis and for the mixture of all specifications.\n\n"
           + md(["Scenario", "True mean", "tau2", "k", "Floor binds (%)", "Ref HKSJ coverage", "Mixture coverage",
                 "Ref HKSJ excludes 0", "Mixture excludes 0"], rows))

# Table 8: simulation with corpus k and variances (post hoc)
cs = sorted([json.loads(l) for l in open(R / "corpus_sim_cells.jsonl", encoding="utf-8") if l.strip()], key=lambda r: (r["scen"], r["I2"]))
rows = []
for r in cs:
    a = r["all"]
    rows.append([{"S1": "Clean", "S2": "Outliers"}[r["scen"]], f"{r['I2']:g}"]
                + [f"{100 * a['coverage'][m]:.1f}" for m in ("ref_wald", "ref_hksj", "sdma", "wl", "naive_iv")]
                + [f"{100 * a['false_robust'][m]:.1f}" for m in ("wl", "pct95")]
                + [f"{100 * a['d_cov_wl_minus_hksj']:+.1f} ({100 * a['se_d_cov_wl_minus_hksj'] if 'se_d_cov_wl_minus_hksj' in a else 100 * a['se_d_cov']:.2f})"])
T["T8"] = ("**Table 8.** Simulation with the number of studies and the within-study variances taken from corpus reviews "
           "(post hoc), true mean 0, 2,000 replications per row. Coverage (%) of the true mean; percentage of runs calling the "
           "null effect robust for the mixture and for the 95% rule; last column: coverage difference mixture minus reference "
           "HKSJ with its paired Monte Carlo SE, in percentage points. I2 is the target between-study share of variance.\n\n"
           + md(["Scenario", "I2", "Ref Wald", "Ref HKSJ", "Single-dataset", "Mixture", "IV pool", "Mixture robust (%)",
                 "95% rule robust (%)", "Mixture minus HKSJ (SE)"], rows))
json.dump(T, open(R / "tables_md.json", "w"), indent=1)
print({k: len(v) for k, v in T.items()})
