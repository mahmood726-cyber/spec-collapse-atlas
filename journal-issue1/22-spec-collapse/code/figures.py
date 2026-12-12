"""Figures (300 dpi PNG) from results/. Run: python figures.py"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
R = HERE.parent / "results"; F = HERE.parent / "figures"; F.mkdir(exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 100})
COL = {"ref_wald": "#0072B2", "ref_hksj": "#56B4E9", "median_spec": "#009E73", "naive_iv": "#D55E00",
       "sdma": "#CC79A7", "wl": "#000000", "pct50": "#E69F00", "pct95": "#999999", "any_sig": "#F0E442"}
NAME = {"ref_wald": "Reference (REML, Wald)", "ref_hksj": "Reference (REML, HKSJ floor)", "median_spec": "Median limits",
        "naive_iv": "Inverse-variance pool", "sdma": "Single-dataset MA", "wl": "Mixture interval",
        "pct50": ">= 50% significant", "pct95": ">= 95% significant", "any_sig": "Any significant"}

# ---- Figure 1: corpus
old = pd.read_csv(R / "table_rules_old.csv").set_index("rule"); new = pd.read_csv(R / "table_rules_primary.csv").set_index("rule")
order = ["pct95", "wl", "ref_hksj", "median_spec", "pct50", "sdma", "ref_wald", "any_bonf", "any_sig", "naive_iv"]
lab = {**NAME, "any_bonf": "Any significant (Bonferroni)"}
fig, ax = plt.subplots(figsize=(6.6, 3.8))
for i, r in enumerate(order):
    ax.errorbar(new.loc[r, "pct"], i, xerr=[[new.loc[r, "pct"] - new.loc[r, "ci_lo"]], [new.loc[r, "ci_hi"] - new.loc[r, "pct"]]],
                fmt="o", color="#0072B2", capsize=2, label="Corrected inputs (n=%d)" % new.loc[r, "n"] if i == 0 else None)
    ax.plot(old.loc[r, "pct"], i, "D", mfc="none", color="#D55E00", ms=5, label="Shipped loader (n=%d)" % old.loc[r, "n"] if i == 0 else None)
ax.set_yticks(range(len(order))); ax.set_yticklabels([lab[r] for r in order]); ax.set_xlim(0, 100)
ax.set_xlabel("Reviews called robust (%)"); ax.legend(loc="lower right", frameon=False)
fig.tight_layout(); fig.savefig(F / "fig1_corpus_rules.png", dpi=300); plt.close(fig)

# ---- simulation figures
cells = pd.DataFrame([json.loads(l) for l in open(R / "sim_cells.jsonl", encoding="utf-8")])
def get(scen, mu, tau2, k):
    r = cells[(cells.scen == scen) & (cells.mu == mu) & (np.isclose(cells.tau2, tau2)) & (cells.k == k)]
    return r.iloc[0] if len(r) else None
KS = [3, 5, 10, 20, 40]; T2 = [0.0, 0.02, 0.10]
cov_rules = ["ref_wald", "ref_hksj", "median_spec", "sdma", "wl", "naive_iv"]

def panel_lines(ax, scen, mu, tau2, kind, rules, reps):
    for r in rules:
        ys = []
        for k in KS:
            c = get(scen, mu, tau2, k); ys.append(np.nan if c is None else (c["coverage"][r] if kind == "coverage" else c["excl0"][r]))
        ax.plot(KS, ys, "-o", ms=3, color=COL[r], label=NAME[r])
    ax.set_xscale("log"); ax.set_xticks(KS); ax.set_xticklabels(KS)

# Fig 2: coverage, S1, mu=0
fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.0), sharey=True)
for ax, t2 in zip(axs, T2):
    panel_lines(ax, "S1", 0.0, t2, "coverage", cov_rules, 1000)
    se = 1.96 * np.sqrt(0.95 * 0.05 / 1000)
    ax.axhline(0.95, color="grey", lw=0.8); ax.axhspan(0.95 - se, 0.95 + se, color="grey", alpha=0.15, lw=0)
    ax.set_title(r"$\tau^2$ = %g" % t2); ax.set_xlabel("Studies (k)"); ax.set_ylim(0, 1.02)
axs[0].set_ylabel("Coverage of true mean"); axs[0].legend(fontsize=6.5, frameon=False, loc="center", bbox_to_anchor=(0.55, 0.52))
fig.tight_layout(); fig.savefig(F / "fig2_coverage_clean.png", dpi=300); plt.close(fig)

# Fig 3: coverage by scenario, tau2 = 0.02, mu = 0
fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.0), sharey=True)
for ax, sc, nm in zip(axs, ["S1", "S2", "S3"], ["Clean", "Outliers", "Selective reporting"]):
    panel_lines(ax, sc, 0.0, 0.02, "coverage", cov_rules, 1000)
    ax.axhline(0.95, color="grey", lw=0.8); ax.set_title(nm); ax.set_xlabel("Studies (k)"); ax.set_ylim(0, 1.02)
axs[0].set_ylabel(r"Coverage of true mean ($\tau^2$ = 0.02)"); axs[0].legend(fontsize=6.5, frameon=False, loc="center", bbox_to_anchor=(0.55, 0.52))
fig.tight_layout(); fig.savefig(F / "fig3_coverage_scenarios.png", dpi=300); plt.close(fig)

# Fig 4: rate of excluding zero when mu = 0, by scenario, tau2 = 0.02
fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.0), sharey=True)
rr = ["ref_wald", "ref_hksj", "median_spec", "sdma", "wl", "naive_iv", "pct50", "pct95", "any_sig"]
for ax, sc, nm in zip(axs, ["S1", "S2", "S3"], ["Clean", "Outliers", "Selective reporting"]):
    panel_lines(ax, sc, 0.0, 0.02, "excl0", rr, 1000)
    ax.axhline(0.05, color="grey", lw=0.8); ax.set_title(nm); ax.set_xlabel("Studies (k)"); ax.set_ylim(0, 1.02)
axs[0].set_ylabel("Called robust when true mean = 0\n" + r"($\tau^2$ = 0.02)")
h, l = axs[0].get_legend_handles_labels()
fig.set_size_inches(7.2, 3.8); fig.tight_layout(rect=(0, 0.2, 1, 1))
fig.legend(h, l, fontsize=6.5, frameon=False, loc="lower center", ncol=3); fig.savefig(F / "fig4_type1_scenarios.png", dpi=300); plt.close(fig)
print("figures written")
