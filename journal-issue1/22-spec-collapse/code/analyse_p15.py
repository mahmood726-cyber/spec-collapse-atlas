"""Re-analysis of the HKSJ floor in the Pairwise70 collection (see ../ANALYSIS_PLAN.md).

Usage:  python analyse.py --data <Pairwise70/data> --work <dir for study-level files>
Writes ../results/analyses.csv (one row per loaded meta-analysis) and, in --work,
study_effects.csv (study-level y and v; derived from Cochrane data, not for release).
"""
from __future__ import annotations

import argparse
import hashlib
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
from loader_p15 import load_all_reviews

Z = stats.norm.ppf(0.975)
RATIO = {"RR", "OR", "PETO", "GIV_RATIO"}


def num(df, col):
    if col not in df.columns:
        return np.full(len(df), np.nan)
    return pd.to_numeric(df[col], errors="coerce").to_numpy(float)


# ---------------------------------------------------------------- study effects
def binary_effect(measure, a, n1, c, n2):
    """Return y, v on the analysis scale; NaN where not estimable."""
    with np.errstate(all="ignore"):
        ok = (n1 > 0) & (n2 > 0) & (a >= 0) & (c >= 0) & (a <= n1) & (c <= n2)
        b, d = n1 - a, n2 - c
        if measure in ("RR", "OR"):
            ok &= ~((a == 0) & (c == 0)) & ~((b == 0) & (d == 0))
            cc = np.where((a == 0) | (b == 0) | (c == 0) | (d == 0), 0.5, 0.0)
            A, B, C, D = a + cc, b + cc, c + cc, d + cc
            if measure == "RR":
                y = np.log((A / (A + B)) / (C / (C + D)))
                v = 1 / A - 1 / (A + B) + 1 / C - 1 / (C + D)
            else:
                y = np.log(A * D / (B * C))
                v = 1 / A + 1 / B + 1 / C + 1 / D
        elif measure == "RD":
            p1, p2 = a / n1, c / n2
            y = p1 - p2
            v = p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2
            m1, m2 = n1 + 1, n2 + 1
            q1, q2 = (a + .5) / m1, (c + .5) / m2
            v = np.where(v > 0, v, q1 * (1 - q1) / m1 + q2 * (1 - q2) / m2)
        else:  # PETO
            N, m = n1 + n2, a + c
            E = n1 * m / N
            V = n1 * n2 * m * (N - m) / (N ** 2 * (N - 1))
            y = (a - E) / V
            v = 1 / V
        bad = ~ok | ~np.isfinite(y) | ~np.isfinite(v) | ~(v > 0)
    return np.where(bad, np.nan, y), np.where(bad, np.nan, v)


def continuous_effect(measure, m1, s1, n1, m2, s2, n2):
    with np.errstate(all="ignore"):
        ok = (n1 > 0) & (n2 > 0) & (s1 > 0) & (s2 > 0)
        if measure == "MD":
            y = m1 - m2
            v = s1 ** 2 / n1 + s2 ** 2 / n2
        else:  # SMD: Hedges' adjusted g with the RevMan variance
            N = n1 + n2
            ok &= N > 3.94
            sp = np.sqrt(((n1 - 1) * s1 ** 2 + (n2 - 1) * s2 ** 2) / (N - 2))
            y = (m1 - m2) / sp * (1 - 3 / (4 * N - 9))
            v = N / (n1 * n2) + y ** 2 / (2 * (N - 3.94))
        bad = ~ok | ~np.isfinite(y) | ~np.isfinite(v) | ~(v > 0)
    return np.where(bad, np.nan, y), np.where(bad, np.nan, v)


def rr_all_events(df, y, v):
    """Review handling (added at review): a risk-ratio study with only events in both arms is
    stored with RR = 1 and the variance of the 0.5-corrected table."""
    a, n1 = num(df, "Experimental.cases"), num(df, "Experimental.N")
    c, n2 = num(df, "Control.cases"), num(df, "Control.N")
    with np.errstate(all="ignore"):
        both = (n1 > 0) & (n2 > 0) & (a == n1) & (c == n2)
        v_all = 1 / (a + .5) - 1 / (n1 + 1) + 1 / (c + .5) - 1 / (n2 + 1)
    return np.where(both, 0.0, y), np.where(both, v_all, v), int(both.sum())


def effects_for(measure, df):
    if measure in ("RR", "OR", "RD", "PETO"):
        return binary_effect(measure, num(df, "Experimental.cases"), num(df, "Experimental.N"),
                             num(df, "Control.cases"), num(df, "Control.N"))
    if measure in ("MD", "SMD"):
        return continuous_effect(measure, num(df, "Experimental.mean"), num(df, "Experimental.SD"),
                                 num(df, "Experimental.N"), num(df, "Control.mean"),
                                 num(df, "Control.SD"), num(df, "Control.N"))
    y, se = num(df, "GIV.Mean"), num(df, "GIV.SE")
    bad = ~np.isfinite(y) | ~(se > 0)
    return np.where(bad, np.nan, y), np.where(bad, np.nan, se ** 2)


def matches(measure, y, df):
    """Share of estimable studies whose recomputed estimate equals the stored one."""
    stored = num(df, "Mean")
    shown = np.exp(y) if measure in RATIO else y
    use = np.isfinite(y) & np.isfinite(stored)
    if not use.any():
        return 0.0, np.inf, 0
    diff = np.abs(shown[use] - stored[use])
    tol = np.maximum(2e-6, 2e-5 * np.abs(stored[use]))
    return float((diff <= tol).mean()), float(np.median(diff / (np.abs(stored[use]) + 1e-6))), int(use.sum())


def recover_measure(dtype, df):
    cands = {"binary": ["RR", "OR", "PETO", "RD"], "continuous": ["MD", "SMD"],
             "giv": ["GIV_DIFF", "GIV_RATIO"]}[dtype]
    res = []
    for m in cands:
        y, _ = effects_for("GIV" if dtype == "giv" else m, df)
        share, err, n = matches(m, y, df)
        res.append((share, -err, m))
    share, _, m = max(res, key=lambda t: (t[0], t[1]))
    return m, share


# ---------------------------------------------------------------- pooling
def wmean(y, w):
    return float((w * y).sum() / w.sum())


def tau2_dl(y, v, centre=None):
    w = 1 / v
    mu = wmean(y, w) if centre is None else centre
    Q = float((w * (y - mu) ** 2).sum())
    c = w.sum() - (w ** 2).sum() / w.sum()
    return max(0.0, (Q - (len(y) - 1)) / c) if c > 0 else 0.0


def _reml_ll(t2, y, v):
    s = v + t2[:, None]
    w = 1 / s
    sw = w.sum(1)
    mu = (w * y).sum(1) / sw
    return -0.5 * (np.log(s).sum(1) + np.log(sw) + (w * (y - mu[:, None]) ** 2).sum(1))


def _reml_score(t2, y, v):
    w = 1 / (v + t2)
    sw = w.sum()
    mu = (w * y).sum() / sw
    return float(-sw + (w ** 2).sum() / sw + (w ** 2 * (y - mu) ** 2).sum())


def tau2_reml(y, v):
    """Global maximum of the restricted likelihood on [0, upper]: grid, then bisection."""
    upper = 10 * (float(np.var(y, ddof=1)) + float(v.max())) + 1e-12
    grid = np.concatenate([[0.0], np.geomspace(max(v.min() * 1e-4, upper * 1e-12), upper, 400)])
    i = int(np.argmax(_reml_ll(grid, y, v)))
    lo = grid[max(i - 1, 0)]
    hi = grid[min(i + 1, len(grid) - 1)]
    if _reml_score(lo, y, v) <= 0:
        return float(lo)
    if _reml_score(hi, y, v) >= 0:
        return float(hi)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if _reml_score(mid, y, v) > 0:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1e-13 * max(hi, v.min()):
            break
    return float(0.5 * (lo + hi))


def tau2_pm(y, v):
    k = len(y)

    def f(t2):
        w = 1 / (v + t2)
        mu = wmean(y, w)
        return float((w * (y - mu) ** 2).sum()) - (k - 1)

    if f(0.0) <= 0:
        return 0.0
    lo, hi = 0.0, float(np.var(y, ddof=1)) + float(v.max())
    while f(hi) > 0:
        hi *= 2
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1e-13 * max(hi, v.min()):
            break
    return 0.5 * (lo + hi)


def intervals(y, v, t2):
    k = len(y)
    w = 1 / (v + t2)
    sw = float(w.sum())
    mu = wmean(y, w)
    q = float((w * (y - mu) ** 2).sum()) / (k - 1)
    if np.ptp(y) <= 1e-12 * max(1.0, float(np.abs(y).max())):
        q, mu = 0.0, float(y[0])
    t = float(stats.t.ppf(0.975, k - 1))
    se = (1 / sw) ** 0.5
    return {"mu": mu, "se_wald": se, "q": q, "t": t,
            "h_un": t * se * q ** 0.5, "h_fl": t * se * max(1.0, q) ** 0.5, "h_wald": Z * se}


def excludes_null(mu, half):
    return bool(abs(mu) - half > 1e-12)


# ---------------------------------------------------------------- weights model
def weight_model(measure, df, y, v):
    """Which pooling model reproduces the stored study weights (percent)?"""
    stored = num(df, "Weight")
    use = np.isfinite(y)
    if use.sum() < 2:
        return "unmatched"
    s, yy, vv = stored[use], y[use], v[use]
    if not np.isfinite(s).all() or s.sum() <= 0:
        return "unmatched"
    fixed = [1 / vv]
    random = []
    for t2 in (tau2_dl(yy, vv), tau2_reml(yy, vv)):
        random.append(1 / (vv + t2))
    if measure in ("RR", "OR", "RD"):
        a, n1 = num(df, "Experimental.cases")[use], num(df, "Experimental.N")[use]
        c, n2 = num(df, "Control.cases")[use], num(df, "Control.N")[use]
        N = n1 + n2
        mh = {"RR": c * n1 / N, "OR": (n1 - a) * c / N, "RD": n1 * n2 / N}[measure]
        if mh.sum() > 0:
            fixed.append(mh)
            if measure == "RD":
                theta = wmean(yy, mh)
            else:
                num_ = a * n2 / N if measure == "RR" else a * (n2 - c) / N
                theta = np.log(num_.sum() / mh.sum()) if num_.sum() > 0 else None
            if theta is not None:
                random.append(1 / (vv + tau2_dl(yy, vv, centre=float(theta))))

    def hit(cands):
        return any(np.max(np.abs(100 * w / w.sum() - 100 * s / s.sum())) <= 0.05 for w in cands)

    f, r = hit(fixed), hit(random)
    return "both" if f and r else "random" if r else "fixed" if f else "unmatched"


# ---------------------------------------------------------------- driver
def pooled_row(y, v, prefix=""):
    out = {}
    for name, fn in (("reml", tau2_reml), ("dl", tau2_dl), ("pm", tau2_pm)):
        t2 = fn(y, v)
        r = intervals(y, v, t2)
        p = f"{prefix}{name}_"
        out[p + "tau2"] = t2
        for key in ("mu", "q", "h_un", "h_fl", "h_wald"):
            out[p + key] = r[key]
        out[p + "sig_un"] = excludes_null(r["mu"], r["h_un"])
        out[p + "sig_fl"] = excludes_null(r["mu"], r["h_fl"])
        out[p + "sig_wald"] = excludes_null(r["mu"], r["h_wald"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--work", required=True)
    args = ap.parse_args()
    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)

    reviews = load_all_reviews(args.data)
    if len(reviews) != len(list(Path(args.data).glob("*.rda"))):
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
        seen_labels = set()  # study labels already used by an eligible analysis of this review
        for a in r.analyses:
            df = a.df
            if "Applicability" in df.columns:
                df = df[df["Applicability"].astype(str) != "SUBGROUP_ONLY"].reset_index(drop=True)
            cd = r.review_id.split("_")[0]
            row = {"ma_id": a.ma_id, "review": cd, "group": a.analysis_group,
                   "number": a.analysis_number, "dtype": a.data_type.value,
                   "latest_version": r.review_id in keep, "n_rows": len(df)}
            wsum = float(np.nansum(num(a.df, "Weight")))
            row["weight_sum"] = wsum
            row["overall_pooled"] = bool(99 <= wsum <= 101)
            oe = num(df, "O.E")
            row["oe_data"] = bool(np.any(np.nan_to_num(oe) != 0))
            row["dup_label"] = bool(df["Study"].duplicated().any()) if len(df) else False
            if len(df) == 0 or row["oe_data"]:
                rows.append(row)
                continue
            measure, share = recover_measure(row["dtype"], df)
            row["measure"] = measure
            row["match_share"] = share
            row["identified"] = bool(share >= 0.9)
            dt = row["dtype"]
            fallback = {"binary": "OR", "continuous": "MD", "giv": "GIV_DIFF"}[dt]
            used = measure if row["identified"] else fallback
            row["measure_used"] = used
            y, v = effects_for("GIV" if dt == "giv" else used, df)
            ok = np.isfinite(y)
            row["k"] = int(ok.sum())
            if row["k"] >= 2:
                row.update(pooled_row(y[ok], v[ok]))
                row["weight_model"] = weight_model(used, df, y, v) if dt != "giv" or True else None
                for yi, vi in zip(y[ok], v[ok]):
                    studies.append((a.ma_id, yi, vi))
                # stored-CI check of study standard errors
                lo, hi = num(df, "CI.start")[ok], num(df, "CI.end")[ok]
                with np.errstate(all="ignore"):
                    if used in RATIO:
                        lo, hi = np.log(lo), np.log(hi)
                    se_st = (hi - lo) / (2 * Z)
                    good = np.isfinite(se_st) & (se_st > 0)
                    rel = np.abs(np.sqrt(v[ok][good]) / se_st[good] - 1)
                row["se_checked"] = int(good.sum())
                row["se_agree"] = int((rel <= 1e-3).sum())
                # overlap within a review (added at review)
                pairs = sorted(f"{yi:.7g}:{vi:.7g}" for yi, vi in zip(y[ok], v[ok]))
                row["data_key"] = hashlib.sha1("|".join(pairs).encode()).hexdigest()[:16]
                if (r.review_id in keep and row["overall_pooled"] and row["identified"]):
                    labels = set(df["Study"][ok].astype(str))
                    row["no_shared_label"] = not (labels & seen_labels)
                    if row["no_shared_label"]:
                        seen_labels |= labels
            if used == "RR":
                ya, va, n_all = rr_all_events(df, y, v)
                oka = np.isfinite(ya)
                row["k_ae"] = int(oka.sum())
                row["n_all_event"] = n_all
                if row["k_ae"] >= 2:
                    row.update(pooled_row(ya[oka], va[oka], prefix="ae_"))
            if dt == "binary":
                yo, vo = effects_for("OR", df)
                oko = np.isfinite(yo)
                row["k_or"] = int(oko.sum())
                if row["k_or"] >= 2:
                    row.update(pooled_row(yo[oko], vo[oko], prefix="or_"))
            rows.append(row)

    out = pd.DataFrame(rows)
    res = HERE.parent / "results"
    res.mkdir(exist_ok=True)
    out.to_csv(res / "analyses.csv", index=False)
    pd.DataFrame(studies, columns=["ma_id", "y", "v"]).to_csv(
        work / "study_effects.csv", index=False, float_format="%.17g")
    print("reviews", len(reviews), "kept CD numbers", len(latest), "analyses", len(out))


if __name__ == "__main__":
    main()
