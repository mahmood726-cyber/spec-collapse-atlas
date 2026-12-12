"""Resolve each reference DOI on CrossRef and (where indexed) PubMed. Writes results/references_resolved.json."""
import json, sys, urllib.request, urllib.parse, time, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
DOIS = [l.split("|") for l in open(sys.argv[1], encoding="utf-8").read().splitlines() if l.strip()]
def get(u):
    req = urllib.request.Request(u, headers={"User-Agent": "reference-check/1.0"})
    return json.load(urllib.request.urlopen(req, timeout=30))
out = []
for key, doi in DOIS:
    rec = {"key": key, "doi": doi}
    try:
        m = get("https://api.crossref.org/works/" + urllib.parse.quote(doi))["message"]
        rec["title"] = m["title"][0]
        rec["authors"] = [(a.get("family", a.get("name", "")), a.get("given", "")) for a in m.get("author", [])]
        rec["journal"] = (m.get("container-title") or [""])[0]
        d = (m.get("issued") or m.get("published") or {}).get("date-parts", [[None]])[0]
        rec["year"] = d[0]; rec["volume"] = m.get("volume"); rec["issue"] = m.get("issue"); rec["pages"] = m.get("page") or m.get("article-number")
    except Exception as e:
        rec["crossref_error"] = repr(e)
    try:
        s = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmode=json&term=" + urllib.parse.quote(doi + "[AID]"))
        rec["pmid"] = (s["esearchresult"]["idlist"] or [None])[0]
    except Exception as e:
        rec["pubmed_error"] = repr(e)
    out.append(rec); time.sleep(0.4)
    print(key, rec.get("year"), rec.get("journal"), "|", (rec.get("title") or "")[:90], "| PMID", rec.get("pmid"), rec.get("crossref_error", ""))
json.dump(out, open(sys.argv[2], "w", encoding="utf-8"), indent=1)
