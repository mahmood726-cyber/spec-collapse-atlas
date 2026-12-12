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
if not os.path.isdir(work):
    sys.exit("Set SPEC_COLLAPSE_WORK to the folder written by extract.py --work (study-level data are not distributed).")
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
has(f"other rules ranged from {min(pc(p,r) for r in rules):.0f}% to {max(pc(p,r) for r in rules):.0f}%", "abstract range")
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
a = pd.read_csv(Path(work) / "analyses_all.csv")
e = a[a.eligible]
has(f"of the {len(e):,} eligible analyses", "eligible analyses")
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
has("A simulation (90 scenarios", "abstract scenarios")
has(f"covered it in {cov(m0,'naive_iv').min():.0f}% to {cov(m0,'naive_iv').max():.0f}% of runs", "abstract naive coverage")
gap = np.abs(cov(s1, "wl") - cov(s1, "ref_hksj")).max(); gap2 = np.abs(cov(s1b, "wl") - cov(s1b, "ref_hksj")).max()
has(f"covered {cov(s1,'wl').min():.0f}% to {cov(s1,'wl').max():.0f}% and stayed within {gap:.1f} percentage points", "abstract clean")
s2k = sel("S2", 0, k=40)
has(f"the mixture covered {cov(s2k,'wl').min():.0f}% to {cov(s2k,'wl').max():.0f}%", "abstract outliers k40")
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
true(nums == list(range(1, 25)), "24 references in order")
first = []
for grp in re.findall(r"\[(\d[\d,\-]*)\]", MD.split("## References")[0]):
    for part in grp.split(","):
        lo, _, hi = part.partition("-")
        first += [i for i in range(int(lo), int(hi or lo) + 1) if i not in first]
true(first == list(range(1, 25)), f"citation order {first}")
for banned in ["paper 15", "CHECKS.md", "REVIEW.md", "18a3559", "corrected interval", "weighted-likelihood interval"]:
    true(banned not in MD, "banned text present: " + banned)

print(f"abstract words {words}; checks passed {n_ok}; mismatches {len(bad)}")
for x in bad:
    print("  ", x[:300])
sys.exit(1 if bad else 0)
