"""Corpus runs (plan: see header of simulate.py and the manuscript Methods).
Modes:
  old        A1: the shipped project's loader (fragility-atlas src/loader.py, read-only) on all 595 files
  primary    A2: corrected inputs, one analysis per review (most studies)
  all        A3: corrected inputs, every eligible analysis with k >= 3
  primary_nofloor  A4: as primary, HKSJ without the floor
Output: results/corpus_<mode>.jsonl (one line per analysis; restartable).
"""
import argparse, glob, json, math, os, sys
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.dont_write_bytecode = True
from spec_collapse import engine
from spec_collapse.engine import enumerate_specs
from rules import all_rules

RES = HERE.parent / "results"


def need(var, what):
    v = os.environ.get(var)
    if not v or not os.path.isdir(v):
        raise SystemExit(f"Set {var} to {what}. No default is provided and study-level data are not distributed.")
    return v


BONF_CL = 1 - 0.05 / 36


def evaluate(y, v):
    specs = enumerate_specs(list(y), list(v))
    sb = enumerate_specs(list(y), list(v), cl=BONF_CL)
    res = all_rules(specs, any_bonf=any(s["significant"] for s in sb))
    out = {"n_specs": len(specs)}
    ref = res["ref_wald"]; rw = ref["hi"] - ref["lo"]
    for k, d in res.items():
        out[k + "_robust"] = bool(d["robust"])
        if not math.isnan(d["lo"]):
            out[k + "_lo"], out[k + "_hi"] = d["lo"], d["hi"]
            out[k + "_wr"] = (d["hi"] - d["lo"]) / rw if rw > 0 else float("nan")
    out["pct_sig"] = float(np.mean([s["significant"] for s in specs]))
    return out


def done_ids(path):
    s = set()
    if path.exists():
        for line in path.read_text(encoding="utf-8").splitlines():
            if line.strip():
                s.add(json.loads(line)["id"])
    return s


def tasks_old():
    sys.path.insert(0, need("FRAGILITY_ATLAS_PATH", "the fragility-atlas project folder"))
    from src.loader import load_review
    corpus = need("SPEC_COLLAPSE_CORPUS", "the folder holding the Pairwise70 CD*.rda files")
    for f in sorted(glob.glob(os.path.join(corpus, "CD*.rda"))):
        try:
            r = load_review(f)
        except Exception:
            continue
        if r is None or r.k < 3:
            continue
        yield (Path(f).stem, r.review_id, list(r.yi), [float(s) ** 2 for s in r.sei],
               {"scale": r.scale, "analysis": r.analysis_name})


def tasks_new(mode):
    WORK = Path(need("SPEC_COLLAPSE_WORK", "the folder written by extract.py --work"))
    a = pd.read_csv(WORK / "analyses_all.csv"); e = a[a.eligible].copy()
    if mode != "all":
        e = e.sort_values(["review", "k", "group", "number"], ascending=[True, False, True, True])
        e = e.drop_duplicates("review", keep="first")
    if mode == "all":   # deviation from plan A3: seeded random sample of 1,500 analyses (full set too slow on shared PC)
        e = e.sample(n=1500, random_state=20261209).sort_values(["review", "group", "number"])
    st = pd.read_csv(WORK / "study_effects.csv")
    g = {k: d for k, d in st.groupby("ma_id", sort=False)}
    for _, r in e.iterrows():
        d = g[r.ma_id]
        yield (r.ma_id, r.review, list(d.y), list(d.v),
               {"dtype": r["dtype"], "measure": r.measure_used, "ratio": bool(r.ratio_scale)})


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("mode"); a = ap.parse_args()
    if a.mode == "primary_nofloor":
        engine.FLOOR = False
    out = RES / f"corpus_{a.mode}.jsonl"
    done = done_ids(out)
    it = tasks_old() if a.mode == "old" else tasks_new("primary" if a.mode.startswith("primary") else "all")
    n = 0
    with open(out, "a", encoding="utf-8") as f:
        for id_, rev, y, v, meta in it:
            if id_ in done or len(y) < 3:
                continue
            try:
                r = evaluate(y, v)
            except Exception as ex:
                r = {"error": repr(ex)}
            r.update({"id": id_, "review": rev, "k": len(y), **meta})
            f.write(json.dumps(r) + "\n"); f.flush(); n += 1
            if n % 50 == 0:
                print(a.mode, n, flush=True)
    print("finished", a.mode, "new rows", n)


if __name__ == "__main__":
    main()
