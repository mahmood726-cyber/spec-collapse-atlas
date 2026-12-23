"""POST HOC (written 23 December 2026, after the main simulation, after review): paired Monte Carlo
standard errors for the mixture minus reference-HKSJ differences.
Re-runs every cell of simulate.py with the same generator, seeds (20261209 + cell index) and replication counts,
keeps the per-replication indicators, and reports for each cell the mean paired difference (mixture minus
reference HKSJ) in coverage and in the rate of excluding zero, with its paired Monte Carlo SE
(sd of the per-replication difference / sqrt(reps)). It also checks that the re-run reproduces the stored
marginal values in results/sim_cells.jsonl exactly (field `matches_stored`).
simulate.py and rules.py are not modified.
Usage: python paired_se.py [--workers 2]  -> results/paired_se_cells.jsonl (restartable)
"""
import argparse, itertools, json, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
from spec_collapse.engine import enumerate_specs
from rules import all_rules
from simulate import gen, KS, TAU2, SCEN, MUS

OUT = HERE.parent / "results" / "paired_se_cells.jsonl"
STORED = {c["idx"]: c for c in (json.loads(l) for l in (HERE.parent / "results" / "sim_cells.jsonl").read_text(encoding="utf-8").splitlines() if l.strip())}


def run_cell(args):
    idx, k, tau2, scen, mu, reps = args
    rng = np.random.default_rng(20261209 + idx)
    cw, ch, ew, eh = [], [], [], []
    for _ in range(reps):
        y, v = gen(rng, k, mu, tau2, scen)
        res = all_rules(enumerate_specs(y, v))
        a, b = res["wl"], res["ref_hksj"]
        cw.append(a["lo"] <= mu <= a["hi"]); ch.append(b["lo"] <= mu <= b["hi"])
        ew.append(a["robust"]); eh.append(b["robust"])
    cw, ch, ew, eh = (np.array(x, float) for x in (cw, ch, ew, eh))
    dc, de = cw - ch, ew - eh
    s = STORED[idx]
    ok = abs(cw.mean() - s["coverage"]["wl"]) < 1e-12 and abs(ch.mean() - s["coverage"]["ref_hksj"]) < 1e-12 \
        and abs(ew.mean() - s["excl0"]["wl"]) < 1e-12 and abs(eh.mean() - s["excl0"]["ref_hksj"]) < 1e-12
    return {"idx": idx, "k": k, "tau2": tau2, "scen": scen, "mu": mu, "reps": reps,
            "cov_wl": cw.mean(), "cov_hksj": ch.mean(), "d_cov": dc.mean(), "se_d_cov": dc.std(ddof=1) / np.sqrt(reps),
            "excl_wl": ew.mean(), "excl_hksj": eh.mean(), "d_excl": de.mean(), "se_d_excl": de.std(ddof=1) / np.sqrt(reps),
            "n_discordant_cov": int((dc != 0).sum()), "matches_stored": bool(ok)}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--only", type=int, nargs="*", help="cell indices (timing/testing)")
    a = ap.parse_args()
    done = set()
    if OUT.exists():
        done = {json.loads(l)["idx"] for l in OUT.read_text(encoding="utf-8").splitlines() if l.strip()}
    cells = [(i, k, t, s, m, 1000 if m == 0 else 500)
             for i, (s, m, t, k) in enumerate(itertools.product(SCEN, MUS, TAU2, KS))
             if i not in done and (not a.only or i in a.only)]
    print(len(done), "done;", len(cells), "to run", flush=True)
    with Pool(min(a.workers, 2)) as p, open(OUT, "a", encoding="utf-8") as f:
        for r in p.imap_unordered(run_cell, cells):
            f.write(json.dumps(r) + "\n"); f.flush()
            print("cell", r["idx"], r["scen"], r["mu"], r["tau2"], r["k"], "match" if r["matches_stored"] else "MISMATCH", flush=True)


if __name__ == "__main__":
    main()
