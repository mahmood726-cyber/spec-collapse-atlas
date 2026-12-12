"""Coverage simulation (ADEMP). DESIGN WRITTEN 9 December 2026 (15:45 local) BEFORE ANY RUN.
The SHA-256 of this file at that time is in results/sim_script_sha256_before_run.txt.

Status: post hoc relative to the shipped project, which had already reported a null simulation
(naive type-I 70-81%, weighted-likelihood coverage 0.94-0.99). Not blind.

Aims. Find when the choice of aggregator of one data set's specifications changes coverage of the
true mean and the type-I error / power of a "robust" call, and when it does not.

Data-generating mechanisms. k in {3,5,10,20,40}. v_i = exp(N(log 0.05, 0.6^2)).
theta_i ~ N(mu, tau^2), tau^2 in {0, 0.02, 0.10}; y_i ~ N(theta_i, v_i); mu in {0, 0.2}.
  S1 clean.
  S2 outliers: each study w.p. 0.1 has 3*sqrt(v_i + tau^2) added to y_i.
  S3 selective reporting: a study with one-sided p > 0.025 (favouring mu > 0) is kept w.p. 0.4;
     generate until k kept. Target stays mu, so all methods are expected to be biased.
Estimand: mu (mean of the true effects before selection).
Methods: from the same specification grid (36 specs, fewer at small k): ref_wald, ref_hksj, median_spec,
  naive_iv, sdma (equal-weight common-effect single-dataset MA), wl (weighted-likelihood mixture);
  decision rules pct50, pct95, any_sig.
Performance: coverage of mu by the 95% interval (+ Monte Carlo SE), mean width, rate of "excludes 0"
  (type I when mu=0, power when mu=0.2). Reps 1000 (mu=0) and 500 (mu=0.2). Seed = 20261209 + cell index.
Hypotheses (written before running):
  H1 naive_iv coverage far below 0.95 in every cell; type-I far above 0.05.
  H2 wl coverage close to ref_hksj; not clearly better in S1, perhaps wider.
  H3 sdma coverage close to ref_wald (anti-conservative with heterogeneity).
  H4 in S3 all methods under-cover at larger k; no aggregator repairs it.
Restartable: one JSON line per cell appended to results/sim_cells.jsonl; finished cells are skipped.
Usage: python simulate.py --workers 2
"""
import argparse, itertools, json, os, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
from spec_collapse.engine import enumerate_specs
from rules import all_rules

OUT = HERE.parent / "results" / "sim_cells.jsonl"
KS = [3, 5, 10, 20, 40]
TAU2 = [0.0, 0.02, 0.10]
SCEN = ["S1", "S2", "S3"]
MUS = [0.0, 0.2]
SIMRULES = ["ref_wald", "ref_hksj", "median_spec", "naive_iv", "sdma", "wl", "pct50", "pct95", "any_sig"]


def gen(rng, k, mu, tau2, scen):
    ys, vs = [], []
    while len(ys) < k:
        v = float(np.exp(rng.normal(np.log(0.05), 0.6)))
        th = rng.normal(mu, np.sqrt(tau2))
        y = rng.normal(th, np.sqrt(v))
        if scen == "S2" and rng.random() < 0.1:
            y += 3 * np.sqrt(v + tau2)
        if scen == "S3":
            p1 = 1 - __import__("scipy.stats").stats.norm.cdf(y / np.sqrt(v))
            if p1 > 0.025 and rng.random() > 0.4:
                continue
        ys.append(float(y)); vs.append(v)
    return ys, vs


def run_cell(args):
    idx, k, tau2, scen, mu, reps = args
    rng = np.random.default_rng(20261209 + idx)
    cov = {r: 0 for r in SIMRULES}; exc = {r: 0 for r in SIMRULES}; wid = {r: 0.0 for r in SIMRULES}
    nint = 0
    for _ in range(reps):
        y, v = gen(rng, k, mu, tau2, scen)
        res = all_rules(enumerate_specs(y, v))
        for r in SIMRULES:
            d = res[r]
            exc[r] += d["robust"]
            if r in ("pct50", "pct95", "any_sig"):
                continue
            cov[r] += (d["lo"] <= mu <= d["hi"]); wid[r] += d["hi"] - d["lo"]
    return {"idx": idx, "k": k, "tau2": tau2, "scen": scen, "mu": mu, "reps": reps,
            "coverage": {r: cov[r] / reps for r in SIMRULES if r in cov and r not in ("pct50", "pct95", "any_sig")},
            "width": {r: wid[r] / reps for r in SIMRULES if r not in ("pct50", "pct95", "any_sig")},
            "excl0": {r: exc[r] / reps for r in SIMRULES}}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    workers = min(a.workers, 2)
    done = set()
    if OUT.exists():
        for line in OUT.read_text(encoding="utf-8").splitlines():
            if line.strip():
                done.add(json.loads(line)["idx"])
    cells = []
    for idx, (scen, mu, tau2, k) in enumerate(itertools.product(SCEN, MUS, TAU2, KS)):
        if idx not in done:
            cells.append((idx, k, tau2, scen, mu, 1000 if mu == 0 else 500))
    print(len(done), "done;", len(cells), "to run", flush=True)
    t0 = time.time()
    with Pool(workers) as p, open(OUT, "a", encoding="utf-8") as f:
        for r in p.imap_unordered(run_cell, cells):
            f.write(json.dumps(r) + "\n"); f.flush()
            print(f"cell {r['idx']} {r['scen']} mu={r['mu']} tau2={r['tau2']} k={r['k']} "
                  f"t={time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
