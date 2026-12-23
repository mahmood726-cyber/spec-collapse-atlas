"""POST HOC (written 23 December 2026, after review): simulation block whose numbers of studies and
within-study variances come from the corpus. Addresses the concern that the main simulation uses one
log-normal variance model unconnected to real reviews.
Data-generating mechanism: draw one of the 463 primary analyses (corrected inputs) with 3 <= k <= 40 uniformly at random,
use its k and its k study variances v_i exactly as stored (on the scale of its own effect measure). True mean 0.
Between-study variance tau2 = I2/(1-I2) * s2, with s2 = (k-1) sum(w) / ((sum w)^2 - sum(w^2)), w = 1/v
(the typical within-study variance of Higgins and Thompson), for I2 = 0, 0.5, 0.75; true effects N(0, tau2),
observed y_i ~ N(theta_i, v_i). Scenarios: S1 clean; S2 contamination as in simulate.py (probability 0.1 per study,
3 sqrt(v_i + tau2) added). Same 36-specification grid and rules as simulate.py (rules.py unchanged).
2,000 replications per block; seed 20261223 + block index. Needs study_effects.csv written by extract.py
(argument --effects), which is not shipped. Output results/corpus_sim_cells.jsonl (shipped).
Usage: python corpus_sim.py --effects <work>/study_effects.csv [--workers 2]
"""
import argparse, json, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
from spec_collapse.engine import enumerate_specs
from rules import all_rules

RES = HERE.parent / "results"
OUT = RES / "corpus_sim_cells.jsonl"
REPS = 2000
RULES = ["ref_wald", "ref_hksj", "median_spec", "naive_iv", "sdma", "wl"]
BANDS = [("3-5", 3, 5), ("6-10", 6, 10), ("11-40", 11, 40)]
POOL = None


def load_pool(effects):
    ids = [json.loads(l)["id"] for l in open(RES / "corpus_primary.jsonl", encoding="utf-8")]
    st = pd.read_csv(effects)
    g = {m: d for m, d in st.groupby("ma_id", sort=False)}
    pool = []
    for i in ids:
        v = list(g[i].v)
        if 3 <= len(v) <= 40 and all(x > 0 and np.isfinite(x) for x in v):
            pool.append((i, v))
    return pool, len(ids)


def init(effects):
    global POOL
    POOL = load_pool(effects)[0]


def run_block(args):
    bidx, scen, i2, reps = args
    rng = np.random.default_rng(20261223 + bidx)
    cov = {b[0]: {r: [] for r in RULES} for b in BANDS}
    exc = {b[0]: {r: [] for r in RULES + ["pct95", "any_sig"]} for b in BANDS}
    for _ in range(reps):
        _, v = POOL[int(rng.integers(len(POOL)))]
        v = np.array(v); k = len(v)
        w = 1 / v
        s2 = (k - 1) * w.sum() / (w.sum() ** 2 - (w ** 2).sum())
        tau2 = i2 / (1 - i2) * s2
        th = rng.normal(0.0, np.sqrt(tau2), k) if tau2 > 0 else np.zeros(k)
        y = rng.normal(th, np.sqrt(v))
        if scen == "S2":
            hit = rng.random(k) < 0.1
            y = y + hit * 3 * np.sqrt(v + tau2)
        res = all_rules(enumerate_specs([float(a) for a in y], [float(a) for a in v]))
        band = next(b[0] for b in BANDS if b[1] <= k <= b[2])
        for r in RULES:
            cov[band][r].append(res[r]["lo"] <= 0.0 <= res[r]["hi"]); exc[band][r].append(res[r]["robust"])
        for r in ("pct95", "any_sig"):
            exc[band][r].append(res[r]["robust"])
        cov[band].setdefault("_pair", []).append(int(res["wl"]["lo"] <= 0 <= res["wl"]["hi"]) - int(res["ref_hksj"]["lo"] <= 0 <= res["ref_hksj"]["hi"]))
    out = {"block": bidx, "scen": scen, "I2": i2, "reps": reps, "bands": {}}
    allc = {r: [] for r in RULES}; alle = {r: [] for r in RULES + ["pct95", "any_sig"]}; allp = []
    for b, _, _ in BANDS:
        n = len(cov[b]["wl"])
        out["bands"][b] = {"n": n, "coverage": {r: float(np.mean(cov[b][r])) for r in RULES} if n else {},
                           "false_robust": {r: float(np.mean(exc[b][r])) for r in exc[b]} if n else {}}
        for r in RULES:
            allc[r] += cov[b][r]
        for r in alle:
            alle[r] += exc[b][r]
        allp += cov[b].get("_pair", [])
    allp = np.array(allp, float)
    out["all"] = {"n": len(allp), "coverage": {r: float(np.mean(allc[r])) for r in RULES},
                  "false_robust": {r: float(np.mean(alle[r])) for r in alle},
                  "d_cov_wl_minus_hksj": float(allp.mean()), "se_d_cov": float(allp.std(ddof=1) / np.sqrt(len(allp)))}
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--effects", required=True); ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--reps", type=int, default=REPS)
    a = ap.parse_args()
    pool, nids = load_pool(a.effects)
    ks = np.array([len(v) for _, v in pool])
    print("pool", len(pool), "of", nids, "primary analyses; k median", np.median(ks), flush=True)
    RES.joinpath("corpus_sim_pool.json").write_text(json.dumps({"pool": len(pool), "primary_analyses": nids,
        "k_median": float(np.median(ks)), "k_iqr": [float(np.percentile(ks, 25)), float(np.percentile(ks, 75))]}), encoding="utf-8")
    blocks = [(j, s, i2, a.reps) for j, (s, i2) in enumerate([(s, i2) for s in ("S1", "S2") for i2 in (0.0, 0.5, 0.75)])]
    done = set()
    if OUT.exists():
        done = {json.loads(l)["block"] for l in OUT.read_text(encoding="utf-8").splitlines() if l.strip()}
    todo = [b for b in blocks if b[0] not in done]
    with Pool(min(a.workers, 2), initializer=init, initargs=(a.effects,)) as p, open(OUT, "a", encoding="utf-8") as f:
        for r in p.imap_unordered(run_block, todo):
            f.write(json.dumps(r) + "\n"); f.flush(); print("block", r["block"], r["scen"], r["I2"], flush=True)


if __name__ == "__main__":
    main()
