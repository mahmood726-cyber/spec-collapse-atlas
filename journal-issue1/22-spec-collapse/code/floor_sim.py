"""POST HOC (written 23 December 2026, after review): simulated effect of the Hartung-Knapp floor.
Reconciles the corpus floor sensitivity (Table 1, verdicts on 460 reviews) with the ablation (coverage).
Same generator and seeds as simulate.py/ablation.py (20261209 + cell index; first `reps` replications), so the
floor-on columns reproduce the ablation. For every replication the 36 specifications are built twice,
engine.FLOOR = True (shipped) and False, and we record coverage of the true mean and whether zero is excluded for
the reference HKSJ analysis, the mixture of all specifications, and the mixture of HKSJ specifications only,
plus whether the floor changed the reference HKSJ interval (floor "binds": Q/(k-1) < 1).
Replications where the unfloored engine raises (division by zero) are counted and dropped from both columns.
Usage: python floor_sim.py [--workers 2] -> results/floor_cells.jsonl (restartable)
"""
import argparse, itertools, json, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
from spec_collapse import engine
from spec_collapse.engine import enumerate_specs
from spec_collapse.aggregators import weighted_likelihood
from rules import pick
from simulate import gen, SCEN, MUS, TAU2, KS

OUT = HERE.parent / "results" / "floor_cells.jsonl"
VAR = ["ref_hksj", "mix_all", "mix_hksj"]


def ints(specs):
    h = [s for s in specs if s["ci_method"] == "HKSJ"]
    a = pick(specs, "REML", "HKSJ")
    return {"ref_hksj": (a["ci_low"], a["ci_high"]),
            "mix_all": tuple(weighted_likelihood(specs, components="t")[k] for k in ("ci_low", "ci_high")),
            "mix_hksj": tuple(weighted_likelihood(h, components="t")[k] for k in ("ci_low", "ci_high"))}


def run_cell(args):
    idx, k, tau2, scen, mu, reps = args
    rng = np.random.default_rng(20261209 + idx)
    acc = {f: {v: {"cov": [], "exc": []} for v in VAR} for f in ("on", "off")}
    binds, fail = 0, 0
    for _ in range(reps):
        y, v = gen(rng, k, mu, tau2, scen)
        try:
            engine.FLOOR = True; on = ints(enumerate_specs(y, v))
            engine.FLOOR = False; off = ints(enumerate_specs(y, v))
        except ZeroDivisionError:
            fail += 1; continue
        finally:
            engine.FLOOR = True
        binds += int(on["ref_hksj"] != off["ref_hksj"])
        for f, d in (("on", on), ("off", off)):
            for n, (lo, hi) in d.items():
                acc[f][n]["cov"].append(lo <= mu <= hi); acc[f][n]["exc"].append(lo > 0 or hi < 0)
    n = reps - fail
    out = {"idx": idx, "k": k, "tau2": tau2, "scen": scen, "mu": mu, "reps": reps, "n_used": n, "n_fail": fail,
           "floor_binds": binds / n}
    for f in ("on", "off"):
        out[f] = {nm: {"cov": float(np.mean(a["cov"])), "exc": float(np.mean(a["exc"]))} for nm, a in acc[f].items()}
    return out


def cells():
    grid = list(itertools.product(SCEN, MUS, TAU2, KS))
    want = [("S1", mu, t, k) for mu in (0.0, 0.2) for t in (0.0, 0.02, 0.10) for k in (5, 10, 20)] + [("S2", 0.0, 0.02, 40)]
    return [(grid.index(w), w[3], w[2], w[0], w[1], 500) for w in want]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    done = set()
    if OUT.exists():
        done = {json.loads(l)["idx"] for l in OUT.read_text(encoding="utf-8").splitlines() if l.strip()}
    todo = [c for c in cells() if c[0] not in done]
    print(len(done), "done;", len(todo), "to run", flush=True)
    with Pool(min(a.workers, 2)) as p, open(OUT, "a", encoding="utf-8") as f:
        for r in p.imap_unordered(run_cell, todo):
            f.write(json.dumps(r) + "\n"); f.flush()
            print("cell", r["idx"], r["scen"], r["mu"], r["tau2"], r["k"], flush=True)


if __name__ == "__main__":
    main()
