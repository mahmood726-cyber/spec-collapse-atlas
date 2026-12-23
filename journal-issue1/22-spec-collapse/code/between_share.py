"""POST HOC (written 23 December 2026, after review): share of the mixture's total variance that comes from the
between-specification spread, share = between / (within + between), using weighted_likelihood's own
`within_var` and `between_var` (t components: within-specification variance inflated by df/(df-2) when df > 2).
(a) Corpus: the 463 primary analyses (corrected inputs), from study_effects.csv (--effects; not shipped).
(b) Simulation: first 100 replications of each S1/S2/S3 cell with true mean 0 (45 cells), same generator and seeds as simulate.py.
Output: results/between_share.json
"""
import argparse, itertools, json, sys
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.dont_write_bytecode = True
from spec_collapse.engine import enumerate_specs
from spec_collapse.aggregators import weighted_likelihood
from simulate import gen, SCEN, MUS, TAU2, KS

RES = HERE.parent / "results"


def share(y, v):
    r = weighted_likelihood(enumerate_specs([float(a) for a in y], [float(a) for a in v]))
    return r["between_var"] / (r["within_var"] + r["between_var"])


def q(x):
    x = np.asarray(x); return {"n": len(x), "median": float(np.median(x)), "q25": float(np.percentile(x, 25)),
                               "q75": float(np.percentile(x, 75)), "q95": float(np.percentile(x, 95)), "max": float(x.max())}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--effects", required=True); a = ap.parse_args()
    ids = [json.loads(l)["id"] for l in open(RES / "corpus_primary.jsonl", encoding="utf-8")]
    st = pd.read_csv(a.effects); g = {m: d for m, d in st.groupby("ma_id", sort=False)}
    corp = [share(list(g[i].y), list(g[i].v)) for i in ids if len(g[i]) >= 3]
    out = {"corpus": q(corp), "corpus_share_over_10pct": int(sum(s > 0.10 for s in corp)),
           "corpus_share_over_25pct": int(sum(s > 0.25 for s in corp)), "simulation": {}}
    for scen in SCEN:
        vals = []
        for idx, (s, mu, t2, k) in enumerate(itertools.product(SCEN, MUS, TAU2, KS)):
            if s != scen or mu != 0.0:
                continue
            rng = np.random.default_rng(20261209 + idx)
            vals += [share(*gen(rng, k, mu, t2, s)) for _ in range(100)]
        out["simulation"][scen] = q(vals)
    (RES / "between_share.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
