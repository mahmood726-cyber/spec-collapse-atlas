"""Old-vs-corrected loader cross-tabs -> results/old_vs_new_crosstab.txt"""
import json, pandas as pd
from pathlib import Path
R = Path(__file__).resolve().parent.parent / "results"
o = pd.DataFrame([json.loads(l) for l in open(R / "corpus_old.jsonl")]); p = pd.DataFrame([json.loads(l) for l in open(R / "corpus_primary.jsonl")])
o["rv"] = o.review.str.split("_").str[0]
oo = o.drop_duplicates("rv", keep="last").set_index("rv"); pp = p.set_index("review"); b = oo.index.intersection(pp.index)
x = pd.DataFrame({"old_scale": oo.loc[b, "scale"], "new_dtype": pp.loc[b, "dtype"], "new_measure": pp.loc[b, "measure"], "same_k": oo.loc[b, "k"] == pp.loc[b, "k"]})
out = ["shared reviews %d; same k %d" % (len(b), x.same_k.sum()), pd.crosstab(x.old_scale, [x.new_dtype, x.new_measure]).to_string()]
ss = b[x.same_k.values]
for r in ["wl", "naive_iv", "ref_wald"]:
    out.append("%s verdict agrees (same-k reviews): %d of %d" % (r, (oo.loc[ss, r + "_robust"] == pp.loc[ss, r + "_robust"]).sum(), len(ss)))
(R / "old_vs_new_crosstab.txt").write_text("\n".join(out), encoding="utf-8"); print("\n".join(out))
