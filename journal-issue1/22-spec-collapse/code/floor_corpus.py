"""POST HOC (23 December 2026): how often the HKSJ floor binds in the corpus and how many verdicts it changes.
Compares results/corpus_primary.jsonl (floor on) with results/corpus_primary_nofloor.jsonl (floor off) on the reviews
that have a result in both (the saved nofloor file has 463 rows, 3 of them error records: division by zero with the floor off).
Output: results/floor_corpus.json"""
import json
from pathlib import Path
import pandas as pd
R = Path(__file__).resolve().parent.parent / "results"
a = pd.DataFrame([json.loads(l) for l in open(R / "corpus_primary.jsonl", encoding="utf-8")]).set_index("id")
raw = pd.DataFrame([json.loads(l) for l in open(R / "corpus_primary_nofloor.jsonl", encoding="utf-8")])
b = raw[raw.error.isna()].set_index("id"); a = a.loc[b.index]
bind = (a.ref_hksj_lo - b.ref_hksj_lo).abs() > 1e-12
out = {"rows_in_nofloor_file": int(len(raw)), "error_rows": int(raw.error.notna().sum()), "n_compared": int(len(b)),
       "floor_binds_reference": int(bind.sum()), "rules": {}}
for r in ["ref_hksj", "wl", "naive_iv", "pct95"]:
    x, y = a[r + "_robust"].astype(bool), b[r + "_robust"].astype(bool)
    out["rules"][r] = {"on": int(x.sum()), "off": int(y.sum()), "to_robust": int((~x & y).sum()), "to_not_robust": int((x & ~y).sum())}
(R / "floor_corpus.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
print(json.dumps(out))
