"""Check the numbers stated in manuscript.md against the saved results.

Run: SPEC_COLLAPSE_WORK=<folder written by extract.py --work> python verify_numbers.py
Each check builds the sentence fragment from the results and requires it, verbatim, in the manuscript.
Exit status 1 on any mismatch.
"""
import hashlib, json, os, re, sys
from pathlib import Path
import numpy as np, pandas as pd

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent.parent
R = ROOT / "results"
work = os.environ.get("SPEC_COLLAPSE_WORK", "")
HAVE_WORK = os.path.isdir(work)   # study-level data are not distributed; without them 1 check is skipped and reported
MD = (ROOT / "manuscript.md").read_text(encoding="utf-8")
load = lambda m: pd.DataFrame([json.loads(l) for l in open(R / f"corpus_{m}.jsonl", encoding="utf-8")])
o, p = load("old"), load("primary")
cells = pd.DataFrame([json.loads(l) for l in open(R / "sim_cells.jsonl", encoding="utf-8")])
n_ok, bad = 0, []


def has(fragment, label):
    global n_ok
    if fragment in MD:
        n_ok += 1
    else:
        bad.append(f"{label}: not found: {fragment}")


def true(cond, label):
    global n_ok
    if cond:
        n_ok += 1
    else:
        bad.append(label)


f1 = lambda x: f"{x:.1f}"
pc = lambda d, r: 100 * d[r + "_robust"].mean()
cnt = lambda d, r: int(d[r + "_robust"].sum())
n = len(p)
rules = ["ref_wald", "ref_hksj", "median_spec", "pct50", "pct95", "any_sig", "any_bonf", "sdma", "wl"]

# ---- corpus
has(f"called {pc(o,'naive_iv'):.0f}% of {len(o)} Cochrane", "abstract old naive")
has(f"against {pc(o,'wl'):.0f}% for its correction", "abstract old mixture")
has(f"one analysis per review, {n} reviews", "abstract n")
has(f"called {f1(pc(p,'naive_iv'))}% of reviews robust and the mixture {f1(pc(p,'wl'))}%", "abstract corrected")
has(f"Hartung-Knapp interval called {f1(pc(p,'ref_hksj'))}%", "abstract reference")
dis = int((p.wl_robust != p.ref_hksj_robust).sum()); cautious = int((p.ref_hksj_robust & ~p.wl_robust).sum())
has(f"in {dis} reviews ({f1(100*dis/n)}%), with the mixture more cautious in {cautious}", "abstract disagreement")
has(f"Other rules ranged from {min(pc(p,r) for r in rules):.0f}% to {max(pc(p,r) for r in rules):.0f}%", "abstract range")
has(f"{cnt(o,'naive_iv')} ({f1(pc(o,'naive_iv'))}%) called robust by inverse-variance", "reproduction naive")
has(f"{cnt(o,'wl')} ({f1(pc(o,'wl'))}%) by the mixture interval, and {int((o.naive_iv_robust & ~o.wl_robust).sum())}", "reproduction mixture")
has(f"called {cnt(p,'naive_iv')} ({f1(pc(p,'naive_iv'))}%) robust and the mixture interval {cnt(p,'wl')} ({f1(pc(p,'wl'))}%)", "corrected")
for r, frag in [("ref_wald", "called {c} reviews ({x}%) robust"), ("ref_hksj", "floored HKSJ interval {c} ({x}%)"),
                ("median_spec", "median limits {c} ({x}%)"), ("pct50", "half of specifications significant {c} ({x}%)"),
                ("pct95", "at least 95% significant {c} ({x}%)"), ("any_sig", "any specification significant {c} ({x}%)"),
                ("any_bonf", "or {c} ({x}%) after a Bonferroni"), ("sdma", "single-dataset meta-analysis {c} ({x}%)")]:
    has(frag.format(c=cnt(p, r), x=f1(pc(p, r))), r)
has(f"Median interval widths, as a multiple of the reference Wald width, were {p.naive_iv_wr.median():.2f} for inverse-variance pooling, "
    f"{p.sdma_wr.median():.2f} for the single-dataset method and {p.wl_wr.median():.2f}", "widths")
d = lambda a, b: int((p[a + "_robust"] != p[b + "_robust"]).sum())
has(f"HKSJ verdict in {d('naive_iv','ref_hksj')} reviews, from the reference Wald verdict in {d('naive_iv','ref_wald')} and from the 95% rule in {d('naive_iv','pct95')}", "naive disagreements")
for m, frag in [("primary_nofloor", "reference HKSJ {a}%, mixture interval {b}%, naive pooling {c}%"),
                ("all", "naive {c}%, reference Wald {w}%, reference HKSJ {a}%, mixture interval {b}%")]:
    q = load(m)
    if "error" in q:
        q = q[q.error.isna()].copy()
    for col in [x for x in q.columns if x.endswith("_robust")]:
        q[col] = q[col].astype(bool)
    has(frag.format(a=f1(pc(q, "ref_hksj")), b=f1(pc(q, "wl")), c=f1(pc(q, "naive_iv")), w=f1(pc(q, "ref_wald"))), m)

# ---- loader comparison
o["rv"] = o.review.str.split("_").str[0]
oo = o.drop_duplicates("rv", keep="last").set_index("rv"); pp = p.set_index("review"); b = oo.index.intersection(pp.index)
same = oo.loc[b, "k"] == pp.loc[b, "k"]
mis = (oo.loc[b, "scale"] == "ratio") & (~pp.loc[b, "ratio"].astype(bool))
rd = int((mis & (pp.loc[b, "measure"] == "RD")).sum())
has(f"Of the {len(b)} reviews present in both runs", "shared")
has(f"same number of studies in {int(same.sum())} ({100*same.mean():.0f}%)", "same k")
has(f"In {int(mis.sum())} reviews the shipped loader used a ratio scale", "scale mismatch")
has(f"({int(mis.sum())-rd} mean differences, standardised mean differences or generic differences; {rd} risk differences)", "scale split")
has(f"In {int((mis & ~same).sum())} of these the study numbers also differed", "mismatch different k")
has(f"among the {int(same.sum())} reviews with equal study number, {int((mis & same).sum())} ({100*(mis & same).sum()/same.sum():.0f}%)", "mismatch same k")
ss = b[same.values]
has(f"mixture interval in {int((oo.loc[ss,'wl_robust']==pp.loc[ss,'wl_robust']).sum())} of {len(ss)}", "agree mixture")

# ---- eligible analyses (study-level work folder)
skipped = 0
if HAVE_WORK:
    a = pd.read_csv(Path(work) / "analyses_all.csv")
    e = a[a.eligible]
    has(f"of the {len(e):,} eligible analyses", "eligible analyses")
else:
    skipped = 1  # the eligible-analyses count needs the study-level folder
has(f"comes from {load('all').review.nunique()} reviews", "sample reviews")

# ---- validation
cmp_ = pd.read_csv(R / "metafor_comparison.csv"); ref = pd.read_csv(R / "metafor_reference.csv")
six = cmp_[cmp_.d_tau2 > 0.999999].merge(ref[["id", "est", "tau2"]], on=["id", "est"])
true(len(six) == 6 and (six.tau2 < 1e-5).all(), "six sets with 100% tau2 difference")
true(six[["d_mu", "d_wald", "d_knha", "d_adhoc"]].max().max() <= cmp_[["d_mu", "d_wald", "d_knha", "d_adhoc"]].max().max(), "six within worst")
has("In six sets the relative difference in tau2 was 100%", "six text")

# ---- simulation
ivals = ["ref_wald", "ref_hksj", "median_spec", "sdma", "wl", "naive_iv"]
def sel(scen=None, mu=None, tau2=None, k=None):
    q = cells
    for col, v in [("scen", scen), ("mu", mu), ("k", k)]:
        if v is not None:
            q = q[q[col] == v]
    if tau2 is not None:
        q = q[np.isclose(q.tau2, tau2)]
    return q
cov = lambda q, r: np.array([100 * x[r] for x in q.coverage])
ex = lambda q, r: np.array([100 * x[r] for x in q.excl0])
m0 = sel(mu=0)
s1, s1b = sel("S1", 0), sel("S1", 0.2)
true(len(cells) == 90, "90 cells")
has("(90 scenarios, 500 or 1,000 replications each)", "abstract scenarios")
has(f"covered it in {cov(m0,'naive_iv').min():.0f}% to {cov(m0,'naive_iv').max():.0f}% of runs", "abstract naive coverage")
gap = np.abs(cov(s1, "wl") - cov(s1, "ref_hksj")).max(); gap2 = np.abs(cov(s1b, "wl") - cov(s1b, "ref_hksj")).max()
has(f"covered {cov(s1,'wl').min():.0f}% to {cov(s1,'wl').max():.0f}% and stayed within {gap:.1f} percentage points", "abstract clean")
s2k = sel("S2", 0, k=40)
has(f"(outliers, 40 studies: {cov(s2k,'wl').min():.0f}% to {cov(s2k,'wl').max():.0f}%)", "abstract outliers k40")
has("normally distributed study results with known within-study variances", "abstract F3 normal/known variance")
has(f"in {cov(s1,'naive_iv').min():.0f}% to {cov(s1,'naive_iv').max():.0f}% of runs (the 15 clean", "clean naive")
has(f"mean {cov(s1,'naive_iv').mean():.0f}%) and called a null effect robust in {ex(s1,'naive_iv').min():.0f}% to {ex(s1,'naive_iv').max():.0f}%", "clean naive error")
has(f"(mean {cov(s1,'wl').mean():.1f}%); the reference HKSJ interval {cov(s1,'ref_hksj').min():.1f}% to 100% (mean {cov(s1,'ref_hksj').mean():.1f}%)", "clean means")
has(f"was {gap:.1f} percentage points, and {gap2:.1f} with true mean 0.2", "gaps")
wr = np.array([x["wl"] / x["ref_hksj"] for x in s1.width])
has(f"in {int((wr>1).sum())} of the 15 cells (mean width ratio {wr.mean():.2f}, range {wr.min():.2f} to {wr.max():.2f})", "width ratio")
has(f"averaged {cov(s1,'ref_wald').mean():.1f}% and fell to {cov(sel('S1',0,0.1,3),'ref_wald')[0]:.0f}%", "wald")
has(f"averaged {cov(s1,'sdma').mean():.1f}% and fell to {cov(sel('S1',0,0.1,5),'sdma')[0]:.0f}%", "sdma")
has(f"at most {ex(s1,'wl').max():.1f}% and {ex(s1,'ref_hksj').max():.1f}% of runs", "mixture error")
has(f"gave at most {ex(s1,'pct95').max():.1f}%, and \"any specification significant\" {ex(s1,'any_sig').min():.0f}% to {ex(s1,'any_sig').max():.0f}%", "counting rules")
pw = sel("S1", 0.2, 0.02, 10)
has(f"excluded zero in {ex(pw,'wl')[0]:.1f}%, the reference HKSJ interval in {ex(pw,'ref_hksj')[0]:.1f}%, reference Wald in {ex(pw,'ref_wald')[0]:.1f}%, and inverse-variance pooling in {ex(pw,'naive_iv')[0]:.1f}%", "power")
has(f"({ex(pw,'pct95')[0]:.1f}% against {ex(pw,'wl')[0]:.1f}% at 10 studies", "discussion power")
diff = lambda s, mu: cov(sel(s, mu), "wl") - cov(sel(s, mu), "ref_hksj")
has(f"by {diff('S2',0).mean():.1f} percentage points of coverage over the reference HKSJ interval on average (at most {diff('S2',0).max():.1f})".replace("by ", "gained ", 1), "S2 gain")
has(f"mean difference {diff('S3',0).mean():.1f}; at most {np.abs(diff('S3',0)).max():.1f}", "S3 gain")
has(f"were {diff('S2',0.2).mean():.1f} (S2) and {diff('S3',0.2).mean():.1f} (S3)", "mu 0.2 means")
big = sel("S3", 0.2, 0.1, 40)
has(f"{cov(big,'wl')[0]:.0f}% against {cov(big,'ref_hksj')[0]:.0f}%", "largest difference")
a2, a3 = sel("S2", 0, 0.02, 40), sel("S3", 0, 0.02, 40)
has(f"covered {cov(a2,'wl')[0]:.0f}% (S2) and {cov(a3,'wl')[0]:.0f}% (S3), against {cov(a2,'ref_hksj')[0]:.0f}% and {cov(a3,'ref_hksj')[0]:.0f}%", "k40 coverage")
q = sel("S3", 0, 0.0)
true(min(cov(q, "wl").min(), cov(q, "ref_hksj").min()) > 93.5, "S3 tau2=0 mean 0 stays close to 95%")
has("with no between-study variance and a true mean of 0", "S3 scope stated")
for s in ("S2", "S3"):
    z = cells[(cells.scen == s) & (cells.k == 40) & (cells.tau2 > 0)]
    true(all((cov(z, r) < 95).all() for r in ivals), f"{s}: all intervals under-cover at k=40, tau2>0")
has(f"to {ex(sel('S2',0),'wl').max():.0f}% (S2) and {ex(sel('S3',0),'wl').max():.0f}% (S3)", "error rise")
has(f"at most {ex(sel('S2',0),'pct95').max():.0f}% and {ex(sel('S3',0),'pct95').max():.0f}%", "95 rule rise")
has(f"coverage of {cov(m0,'naive_iv').min():.0f}% to {cov(m0,'naive_iv').max():.0f}% and error rates of {ex(m0,'naive_iv').min():.0f}% to {ex(m0,'naive_iv').max():.0f}%", "discussion naive")


# ---- post hoc ablation (results/ablation_cells.jsonl)
ab = pd.DataFrame([json.loads(l) for l in open(R / "ablation_cells.jsonl", encoding="utf-8")])
abc = lambda sc, t2, k, m: 100 * ab[(ab.scen == sc) & np.isclose(ab.tau2, t2) & (ab.k == k)].iloc[0].coverage[m]
true(len(ab) == 10 and (ab.reps == 500).all(), "ablation: 10 cells x 500 reps")
cl_ = ab[ab.scen == "S1"]
dw = max(abs(c["mix_all"] - c["mix_wald"]) for c in cl_.coverage) * 100
dh = max(abs(c["mix_all"] - c["mix_hksj"]) for c in cl_.coverage) * 100
has(f"differences of {dw:.1f} points or less in the nine clean scenarios and {abs(abc('S2',0.02,40,'mix_all')-abc('S2',0.02,40,'mix_wald')):.1f} points under contamination", "ablation wald vs all")
true(dh <= dw + 1e-9 or dh < 0.5, "ablation hksj-only close")
has(f"for example {abc('S1',0.1,5,'mix_all_norm'):.1f}% against {abc('S1',0.1,5,'ref_wald'):.1f}% at 5 studies with τ² of 0.10, and {abc('S1',0.02,5,'mix_all_norm'):.1f}% against {abc('S1',0.02,5,'ref_wald'):.1f}% with τ² of 0.02", "ablation normal vs wald")
r5 = ab[(ab.scen == "S1") & np.isclose(ab.tau2, 0.0) & (ab.k == 5)].iloc[0]
has(f"mean width {r5.width['mix_hksj']:.2f} against {r5.width['ref_hksj']:.2f} at 5 studies", "ablation width")
s2 = ab[ab.scen == "S2"].iloc[0]
has(f"covered {100*min(s2.coverage[m] for m in ['mix_all','mix_hksj','mix_wald','mix_all_norm']):.0f}% to {100*max(s2.coverage[m] for m in ['mix_all','mix_hksj','mix_wald','mix_all_norm']):.0f}% against {100*s2.coverage['ref_hksj']:.1f}% for the single floored HKSJ analysis and {100*s2.coverage['ref_wald']:.1f}% for the single Wald analysis, including the mixture with normal components ({100*s2.coverage['mix_all_norm']:.1f}%)", "ablation S2")
mx = max(100 * np.sqrt(x * (1 - x) / 500) for x in [pw_ for pw_ in [ex(pw, "wl")[0] / 100, ex(pw, "ref_hksj")[0] / 100]])
has(f"Monte Carlo standard error of about {mx:.1f} points", "power MC SE")
# the ablation generator reproduces the main run's data: its mix_all coverage is within MC noise of the main run's wl coverage
for _, r_ in ab.iterrows():
    mrow = cells[cells.idx == r_.idx].iloc[0]
    true(abs(100 * r_.coverage["mix_all"] - 100 * mrow.coverage["wl"]) < 3.5, f"ablation cell {r_.idx} consistent with main run")

# ---- post hoc checks added 23 December 2026 (paired SE, floor, corpus-based variances, between-specification share)
pa = pd.DataFrame([json.loads(l) for l in open(R / "paired_se_cells.jsonl", encoding="utf-8")])
true(len(pa) == 90 and pa.idx.nunique() == 90 and bool(pa.matches_stored.all()), "paired: 90 unique cells, all reproduce the stored rates")
p1 = pa[(pa.scen == "S1") & (pa.mu == 0)]
has(f"was {p1.se_d_cov.min()*100:.0f} to {p1.se_d_cov.max()*100:.2f} points", "paired SE range clean")
big1 = p1.loc[p1.d_cov.abs().idxmax()]
has(f"The largest difference, {abs(big1.d_cov)*100:.1f} points (τ² = {big1.tau2:.2f}, {int(big1.k)} studies; SE {big1.se_d_cov*100:.2f})", "paired largest clean")
sig = pa[(pa.se_d_cov > 0) & (pa.d_cov.abs() > 1.96 * pa.se_d_cov)]
has(f"exceeded 1.96 paired SEs in {len(sig)} (the mixture higher in {int((sig.d_cov>0).sum())} and lower in {int((sig.d_cov<0).sum())})", "paired significant cells")
bg = pa.loc[pa.d_cov.idxmax()]
has(f"The largest coverage difference was {bg.d_cov*100:.1f} points (SE {bg.se_d_cov*100:.1f}; selective reporting, {int(bg.k)} studies, τ² = {bg.tau2:.2f}, true mean {bg.mu:g})", "paired largest overall")
pw2 = pa[pa.mu == 0.2]
low = pw2[(pw2.se_d_excl > 0) & (pw2.d_excl < -1.96 * pw2.se_d_excl)]
has(f"lower than the reference HKSJ interval in {int((pw2.d_excl<0).sum())} of {len(pw2)} scenarios (by more than 1.96 paired SEs in {len(low)})", "paired power")
c16 = pa[(pa.scen == "S1") & (pa.mu == 0.2) & np.isclose(pa.tau2, 0) & (pa.k == 5)].iloc[0]
c21 = pa[(pa.scen == "S1") & (pa.mu == 0.2) & np.isclose(pa.tau2, 0.02) & (pa.k == 5)].iloc[0]
has(f"by {abs(c16.d_excl)*100:.1f} points (SE {c16.se_d_excl*100:.1f}) at 5 studies with no heterogeneity and {abs(c21.d_excl)*100:.1f} points (SE {c21.se_d_excl*100:.1f}) at 5 studies with τ² = 0.02", "paired power cells")
c22 = pa[(pa.scen == "S1") & (pa.mu == 0.2) & np.isclose(pa.tau2, 0.02) & (pa.k == 10)].iloc[0]
has(f"of the {abs(c22.d_excl)*100:.1f}-point difference between the mixture and the reference HKSJ interval is {c22.se_d_excl*100:.1f} points", "paired 2.8")
fl = pd.DataFrame([json.loads(l) for l in open(R / "floor_cells.jsonl", encoding="utf-8")])
fc = json.loads((R / "floor_corpus.json").read_text(encoding="utf-8"))
f1c = fl[fl.scen == "S1"]
true(len(fl) == 19 and len(f1c) == 18 and (fl.n_fail == 0).all(), "floor: 19 cells, 18 clean, no failures")
has(f"in {f1c.floor_binds.min()*100:.0f}% to {f1c.floor_binds.max()*100:.0f}% of replications ({fl[fl.scen=='S2'].floor_binds.iloc[0]*100:.0f}% in the contamination scenario)", "floor binds")
has(f"changed the reference interval in {fc['floor_binds_reference']} of {fc['n_compared']} reviews ({100*fc['floor_binds_reference']/fc['n_compared']:.0f}%)", "floor corpus binds")
has(f"moved {fc['rules']['ref_hksj']['to_robust']} reference-HKSJ verdicts and {fc['rules']['wl']['to_robust']} mixture verdicts to \"robust\" and none the other way", "floor corpus flips")
true(fc["rules"]["ref_hksj"]["to_not_robust"] == 0 and fc["rules"]["wl"]["to_not_robust"] == 0, "floor corpus no reverse flips")
has(f"the floor-on counts are {fc['rules']['ref_hksj']['on']} and {fc['rules']['wl']['on']}", "floor corpus on counts")
true(fc["error_rows"] == 3 and fc["rows_in_nofloor_file"] == 463, "nofloor file: 463 rows, 3 errors")
has("the saved results file has 463 rows, three of them error records", "nofloor rows text")
cov_drop = lambda n: max((f1c.on.apply(lambda d: d[n]["cov"]) - f1c.off.apply(lambda d: d[n]["cov"])) * 100)
exc_rise = lambda n: max((f1c.off.apply(lambda d: d[n]["exc"]) - f1c.on.apply(lambda d: d[n]["exc"])) * 100)
has(f"up to {cov_drop('ref_hksj'):.1f} points (98.0% to 93.0%, 5 studies, τ² = 0.02) and that of the mixture by at most {cov_drop('mix_all'):.1f} points", "floor coverage drop")
has(f"for the reference HKSJ interval by up to {exc_rise('ref_hksj'):.1f} points and for the mixture by up to {exc_rise('mix_all'):.1f} points", "floor exclusion rise")
fz = fl[(fl.scen == "S1") & (fl.mu == 0.2) & np.isclose(fl.tau2, 0) & (fl.k == 5)].iloc[0]
has(f"from {100*fz.on['ref_hksj']['exc']:.1f}% to {100*fz.off['ref_hksj']['exc']:.1f}% for the reference interval and from {100*fz.on['mix_all']['exc']:.1f}% to {100*fz.off['mix_all']['exc']:.1f}% for the mixture", "floor example")
fq = fl[(fl.scen == "S1") & (fl.mu == 0) & np.isclose(fl.tau2, 0.02) & (fl.k == 5)].iloc[0]
true(abs(100 * (fq.on["ref_hksj"]["cov"] - fq.off["ref_hksj"]["cov"]) - 5.0) < 1e-6 and abs(100 * fq.on["ref_hksj"]["cov"] - 98.0) < 1e-6, "floor example 98.0 to 93.0")
for _, r_ in fl.iterrows():   # floor-on coverage reproduces the ablation where the cell is in both
    q_ = ab[ab.idx == r_.idx]
    if len(q_) and r_.mu == 0:
        true(abs(r_.on["ref_hksj"]["cov"] - q_.iloc[0].coverage["ref_hksj"]) < 1e-12 and abs(r_.on["mix_all"]["cov"] - q_.iloc[0].coverage["mix_all"]) < 1e-12, f"floor-on = ablation, cell {r_.idx}")
cs = {(r["scen"], r["I2"]): r["all"] for r in (json.loads(l) for l in open(R / "corpus_sim_cells.jsonl", encoding="utf-8"))}
pool = json.loads((R / "corpus_sim_pool.json").read_text(encoding="utf-8"))
true(len(cs) == 6, "corpus sim: 6 blocks")
has(f"of {pool['pool']} corpus analyses (the {pool['primary_analyses']} primary analyses less {pool['primary_analyses']-pool['pool']} with more than 40 studies; median {pool['k_median']:.0f} studies, interquartile range {pool['k_iqr'][0]:g} to {pool['k_iqr'][1]:g})".replace("of 447 corpus", "of 447 corpus"), "corpus sim pool")
pc_ = lambda x: f"{100*x:.1f}"
ivc = [100 * v["coverage"]["naive_iv"] for v in cs.values()]
has(f"covered the true mean in {min(ivc):.0f}% to {max(ivc):.0f}% of runs", "corpus sim IV")
has(f"the mixture interval covered {pc_(cs[('S1',0.0)]['coverage']['wl'])}%, {pc_(cs[('S1',0.5)]['coverage']['wl'])}% and {pc_(cs[('S1',0.75)]['coverage']['wl'])}%, against {pc_(cs[('S1',0.0)]['coverage']['ref_hksj'])}%, {pc_(cs[('S1',0.5)]['coverage']['ref_hksj'])}% and {pc_(cs[('S1',0.75)]['coverage']['ref_hksj'])}%", "corpus sim S1 coverage")
dd = lambda k: f"{100*cs[k]['d_cov_wl_minus_hksj']:+.1f} (SE {100*cs[k]['se_d_cov']:.2f})".replace("-", "-")
has(f"the paired differences were {dd(('S1',0.0))}, {dd(('S1',0.5))} and {dd(('S1',0.75))} points".replace("+0.2", "+0.2"), "corpus sim S1 paired")
has(f"With contamination the two covered {pc_(cs[('S2',0.0)]['coverage']['wl'])}% and {pc_(cs[('S2',0.0)]['coverage']['ref_hksj'])}%, {pc_(cs[('S2',0.5)]['coverage']['wl'])}% and {pc_(cs[('S2',0.5)]['coverage']['ref_hksj'])}%, and {pc_(cs[('S2',0.75)]['coverage']['wl'])}% and {pc_(cs[('S2',0.75)]['coverage']['ref_hksj'])}%", "corpus sim S2")
wald = [100 * v["coverage"]["ref_wald"] for v in cs.values()]; sd_ = [100 * v["coverage"]["sdma"] for v in cs.values()]
has(f"The reference Wald interval covered {min(wald):.0f}% to {max(wald):.0f}% and the single-dataset method {min(sd_):.0f}% to {max(sd_):.0f}%", "corpus sim wald sdma")
has(f"called a null effect robust in {pc_(cs[('S1',0.0)]['false_robust']['wl'])}%, {pc_(cs[('S1',0.5)]['false_robust']['wl'])}% and {pc_(cs[('S1',0.75)]['false_robust']['wl'])}% of clean runs, and the 95% rule in {pc_(cs[('S1',0.0)]['false_robust']['pct95'])}%, {pc_(cs[('S1',0.5)]['false_robust']['pct95'])}% and {pc_(cs[('S1',0.75)]['false_robust']['pct95'])}%", "corpus sim false robust")
true(max(abs(v["d_cov_wl_minus_hksj"]) for v in cs.values()) * 100 < 1.6, "corpus sim: within about 1.5 points")
bs = json.loads((R / "between_share.json").read_text(encoding="utf-8"))
c_ = bs["corpus"]
has(f"a median {100*c_['median']:.1f}% of the total in the {c_['n']} corpus analyses (interquartile range {100*c_['q25']:.1f}% to {100*c_['q75']:.1f}%; 95th percentile {100*c_['q95']:.1f}%), above 10% in {bs['corpus_share_over_10pct']} and above 25% in {bs['corpus_share_over_25pct']}", "between share corpus")
sm = bs["simulation"]
has(f"the median was {100*sm['S1']['median']:.1f}% in the clean scenario, {100*sm['S2']['median']:.1f}% with contamination and {100*sm['S3']['median']:.1f}% with selective reporting", "between share sim")
has(f"(a median {100*c_['median']:.1f}% of the mixture's variance in the corpus) but not always: it exceeded a quarter of the variance in {bs['corpus_share_over_25pct']} of {c_['n']} analyses", "between share discussion")
# literature search record
ls_ = (R / "literature_search_23dec2026.md").read_text(encoding="utf-8")
for frag in ["PMID 40800982", "| 3 | PubMed", "| 27 |", "arXiv:2511.17064"]:
    true(frag in ls_, "search record: " + frag)
has("screened 31 PubMed records and 12 preprint records", "search counts")
true(all(x in ls_ for x in ["(4 not in search 3)", "12 |"]), "search record counts")
# references: every cited item resolved; uncited resolved entries kept apart
res_ = json.loads((R / "references_resolved.json").read_text(encoding="utf-8"))
unc_ = json.loads((R / "references_resolved_uncited.json").read_text(encoding="utf-8"))
true(len(res_) == 23 and len(unc_) == 3, "23 resolved cited + 3 resolved but uncited kept apart")
true(len(res_) + 2 == 25, "23 resolved + preprint + Handbook = 25 references")
# no internal file names in Methods and Results prose (they belong in the reproducibility box and supplementary list)
meth = MD.split("## Methods")[1].split("## Discussion")[0]
box_a, box_b = meth.index("### Reproducibility box"), meth.index("### Validation against metafor")
prose = meth[:box_a] + meth[box_b:]
true(not re.search(r"`[\w./-]+\.(py|jsonl|csv|json|md|R)`", prose), "no file names in Methods/Results prose")
true(not re.search(r"\b(simulate|ablation|paired_se|floor_sim|corpus_sim|resolve_refs|key_numbers)\.py\b", prose), "no script names in prose")

# ---- tables regenerated from results appear unchanged
for key, table in json.loads((R / "tables_md.json").read_text(encoding="utf-8")).items():
    has(table, "table " + key)

# ---- integrity of the recorded hashes, abstract length, references
for line in (R / "sim_script_sha256_before_run.txt").read_text().splitlines():
    if "*" in line:
        h, f = line.split(" *")
        true(hashlib.sha256((ROOT / f).read_bytes()).hexdigest() == h, "hash " + f)
abstract = MD.split("## Abstract")[1].split("## Introduction")[0]
words = len(re.sub(r"\*\*[A-Za-z]+:\*\*", "", abstract).split())
true(words <= 350, f"abstract {words} words")
nums = [int(x) for x in re.findall(r"^(\d+)\. ", MD.split("## References")[1].split("## Appendix")[0], re.M)]
true(nums == list(range(1, 26)), "25 references in order")
first = []
for grp in re.findall(r"\[(\d[\d,\-]*)\]", MD.split("## References")[0]):
    for part in grp.split(","):
        lo, _, hi = part.partition("-")
        first += [i for i in range(int(lo), int(hi or lo) + 1) if i not in first]
true(first == list(range(1, 26)), f"citation order {first}")
for banned in ["paper 15", "CHECKS.md", "REVIEW.md", "18a3559", "corrected interval", "weighted-likelihood interval"]:
    true(banned not in MD, "banned text present: " + banned)

print(f"abstract words {words}; checks passed {n_ok}; mismatches {len(bad)}; skipped (need SPEC_COLLAPSE_WORK) {skipped}")
for x in bad:
    print("  ", x[:300])
sys.exit(1 if bad else 0)
