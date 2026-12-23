"""POST HOC ablation (written 22 December 2026, after the main simulation and after review).
Not part of the design in simulate.py (whose hash is unchanged). Re-uses simulate.gen and the same
seeds (20261209 + cell index), so the first `reps` replications are the same data sets as in the main run.

Question: is the mixture's resemblance to the reference HKSJ interval due to mixing, or to the t
distribution and the Hartung-Knapp floor carried by its components?
Variants (all from the same 36-specification grid):
  mix_all       mixture of all specifications (the paper's mixture; t components)
  mix_hksj      mixture of the HKSJ-floored specifications only (floored t, mixed)
  mix_wald      mixture of the Wald specifications only (t components, no floor, mixed)
  mix_all_norm  mixture of all specifications with normal components (no t)
  ref_hksj      one analysis, REML + floored HKSJ (floored t, no mixing)
  ref_wald      one analysis, REML + Wald
Usage: python ablation.py [--workers 2]   -> results/ablation_cells.jsonl (restartable)
"""
import argparse, json, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
from spec_collapse.engine import enumerate_specs
from spec_collapse.aggregators import weighted_likelihood
from rules import pick
from simulate import gen

OUT = HERE.parent / "results" / "ablation_cells.jsonl"
VARIANTS = ["mix_all", "mix_hksj", "mix_wald", "mix_all_norm", "ref_hksj", "ref_wald"]
# (main-run cell index, k, tau2, scenario, mu, reps); index = position in product(SCEN, MUS, TAU2, KS)


def cell_index(scen, mu, tau2, k):
    import itertools
    from simulate import SCEN, MUS, TAU2, KS
    return list(itertools.product(SCEN, MUS, TAU2, KS)).index((scen, mu, tau2, k))


def intervals(specs):
    h = [s for s in specs if s["ci_method"] == "HKSJ"]
    w = [s for s in specs if s["ci_method"] == "Wald"]
    out = {}
    for name, sp, comp in (("mix_all", specs, "t"), ("mix_hksj", h, "t"), ("mix_wald", w, "t"),
                           ("mix_all_norm", specs, "normal")):
        r = weighted_likelihood(sp, components=comp)
        out[name] = (r["ci_low"], r["ci_high"])
    a = pick(specs, "REML", "HKSJ"); b = pick(specs, "REML", "Wald")
    out["ref_hksj"] = (a["ci_low"], a["ci_high"]); out["ref_wald"] = (b["ci_low"], b["ci_high"])
    return out


def run_cell(args):
    idx, k, tau2, scen, mu, reps = args
    rng = np.random.default_rng(20261209 + idx)
    cov = {v: 0 for v in VARIANTS}; wid = {v: 0.0 for v in VARIANTS}
    for _ in range(reps):
        y, v = gen(rng, k, mu, tau2, scen)
        iv = intervals(enumerate_specs(y, v))
        for n, (lo, hi) in iv.items():
            cov[n] += (lo <= mu <= hi); wid[n] += hi - lo
    return {"idx": idx, "k": k, "tau2": tau2, "scen": scen, "mu": mu, "reps": reps,
            "coverage": {n: cov[n] / reps for n in VARIANTS}, "width": {n: wid[n] / reps for n in VARIANTS}}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    cells = []
    for scen, tau2, k in [("S1", t, k) for t in (0.0, 0.02, 0.10) for k in (5, 10, 20)] + [("S2", 0.02, 40)]:
        cells.append((cell_index(scen, 0.0, tau2, k), k, tau2, scen, 0.0, 500))
    done = set()
    if OUT.exists():
        done = {json.loads(l)["idx"] for l in OUT.read_text(encoding="utf-8").splitlines() if l.strip()}
    todo = [c for c in cells if c[0] not in done]
    print(len(done), "done;", len(todo), "to run", flush=True)
    with Pool(min(a.workers, 2)) as p, open(OUT, "a", encoding="utf-8") as f:
        for r in p.imap_unordered(run_cell, todo):
            f.write(json.dumps(r) + "\n"); f.flush()
            print("cell", r["idx"], r["scen"], r["tau2"], r["k"], flush=True)


if __name__ == "__main__":
    main()
