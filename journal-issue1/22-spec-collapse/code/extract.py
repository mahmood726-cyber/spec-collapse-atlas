"""A2: corrected study-level inputs from Pairwise70.

Uses the metaaudit loader after the grouping/data-type fix (loader_p15.py, verbatim copy of
commit 18a3559) corrected version) and its effect recomputation (analyse_p15.py).
Writes (in --work): analyses_all.csv (one row per loaded analysis with eligibility flags) and
study_effects.csv (ma_id, y, v) for eligible analyses with k >= 3.
Usage: python extract.py --data <Pairwise70 data folder> --work <output folder outside the paper>
"""
import argparse, re, sys
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
from loader_p15 import load_all_reviews
from analyse_p15 import num, recover_measure, effects_for


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--work", required=True)
    a = ap.parse_args()
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    reviews = load_all_reviews(a.data)
    n_files = len(list(Path(a.data).glob("*.rda")))
    if len(reviews) != n_files:
        raise SystemExit("some review files failed to load")
    latest = {}
    for r in reviews:
        m = re.match(r"(CD\d+)(?:_pub(\d+))?", r.review_id)
        cd, pub = m.group(1), int(m.group(2) or 1)
        if cd not in latest or pub > latest[cd][0]:
            latest[cd] = (pub, r.review_id)
    keep = {rid for _, rid in latest.values()}
    rows, studies = [], []
    for r in reviews:
        cd = r.review_id.split("_")[0]
        for an in r.analyses:
            df = an.df
            if "Applicability" in df.columns:
                df = df[df["Applicability"].astype(str) != "SUBGROUP_ONLY"].reset_index(drop=True)
            row = {"ma_id": an.ma_id, "review": cd, "file": r.review_id, "group": an.analysis_group,
                   "number": an.analysis_number, "dtype": an.data_type.value,
                   "latest_version": r.review_id in keep, "n_rows": len(df)}
            wsum = float(np.nansum(num(an.df, "Weight")))
            row["weight_sum"] = wsum
            row["overall_pooled"] = bool(99 <= wsum <= 101)
            oe = num(df, "O.E")
            row["oe_data"] = bool(np.any(np.nan_to_num(oe) != 0))
            row["k"] = 0
            row["identified"] = False
            if len(df) and not row["oe_data"]:
                measure, share = recover_measure(row["dtype"], df)
                row["measure"], row["match_share"] = measure, share
                row["identified"] = bool(share >= 0.9)
                dt = row["dtype"]
                fb = {"binary": "OR", "continuous": "MD", "giv": "GIV_DIFF"}[dt]
                used = measure if row["identified"] else fb
                row["measure_used"] = used
                y, v = effects_for("GIV" if dt == "giv" else used, df)
                ok = np.isfinite(y)
                row["k"] = int(ok.sum())
                row["ratio_scale"] = used in ("RR", "OR", "PETO", "GIV_RATIO")
                row["eligible"] = bool(row["latest_version"] and row["overall_pooled"]
                                       and row["identified"] and row["k"] >= 3)
                if row["eligible"]:
                    for yi, vi in zip(y[ok], v[ok]):
                        studies.append((an.ma_id, yi, vi))
            rows.append(row)
    out = pd.DataFrame(rows)
    out["eligible"] = out.get("eligible", False)
    out["eligible"] = out["eligible"].fillna(False).astype(bool)
    out.to_csv(work / "analyses_all.csv", index=False)
    pd.DataFrame(studies, columns=["ma_id", "y", "v"]).to_csv(work / "study_effects.csv", index=False,
                                                              float_format="%.17g")
    print("files", n_files, "analyses", len(out), "eligible k>=3", int(out.eligible.sum()),
          "reviews with eligible", out[out.eligible].review.nunique())


if __name__ == "__main__":
    main()
