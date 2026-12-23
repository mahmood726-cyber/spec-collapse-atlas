"""Fill tables, figures and references into manuscript_source.md; write manuscript.md and manuscript.docx.
docx writer (adapted)."""
from __future__ import annotations
import json, re, sys
from pathlib import Path
from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

ROOT = Path(__file__).resolve().parent.parent
R = ROOT / "results"
T = json.loads((R / "tables_md.json").read_text(encoding="utf-8"))
REFS = {r["key"]: r for r in json.loads((R / "references_resolved.json").read_text(encoding="utf-8"))}
# Citations are written [@key,@key] in the source and numbered by order of first citation.
def number_citations(md):
    order = []

    def rep(m):
        nums = []
        for k in re.findall(r"@(\w+)", m.group(0)):
            if k not in order:
                order.append(k)
            nums.append(order.index(k) + 1)
        nums.sort()
        out, i = [], 0
        while i < len(nums):
            j = i
            while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
                j += 1
            if j - i >= 2:
                out.append(f"{nums[i]}-{nums[j]}")
            else:
                out += [str(n) for n in nums[i:j + 1]]
            i = j + 1
        return "[" + ",".join(out) + "]"

    md = re.sub(r"\[@\w+(?:,@\w+)*\]", rep, md)
    assert len(order) == 25, f"expected 25 cited references, got {len(order)}"
    return md, order


def fmt_authors(auth):
    names = []
    for fam, giv in auth:
        ini = "".join(p[0] for p in re.split(r"[\s.\-]+", giv) if p)
        names.append(f"{fam} {ini}".strip())
    return ", ".join(names[:6]) + (", et al" if len(names) > 6 else "")


def one_ref(k):
    if k == "BARTOS":
        return ("Bartoš F, Hoogeveen S, Sarafoglou A, Pawel S. Single-dataset meta-analysis for many-analysts and multiverse "
                "studies. arXiv preprint (not peer reviewed). 2025. doi:10.48550/arXiv.2511.17064. Resolved on arXiv and DataCite, 9 December 2026.")
    if k == "HANDBOOK":
        return ("Deeks JJ, Higgins JPT, Altman DG, McKenzie JE, Veroniki AA, Simmonds M, on behalf of the Cochrane Statistical "
                "Methods Group. Chapter 10: Analysing data and undertaking meta-analyses. In: Higgins JPT, Thomas J, Chandler J, "
                "Cumpston M, Li T, Page MJ, et al., editors. Cochrane Handbook for Systematic Reviews of Interventions, version 6.5.1 "
                "(version as stated on the page). Cochrane. Available from: https://www.cochrane.org/authors/handbooks-and-manuals/handbook/current/chapter-10 "
                "(accessed 9 December 2026; section 10.14).")
    r = REFS[k]
    title = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", r["title"])).strip().rstrip(".")
    if title.count("(") > title.count(")"):
        title += ")"
    loc = f"{r['year']}"
    if r.get("volume"):
        loc += f";{r['volume']}"
        if r.get("issue"):
            loc += f"({r['issue']})"
    if r.get("pages"):
        loc += f":{r['pages']}"
    s = f"{fmt_authors(r['authors'])}. {title}. {r['journal']}. {loc}. doi:{r['doi']}."
    if r.get("pmid"):
        s += f" PMID: {r['pmid']}."
    return s


def refs_md(order):
    return "\n".join(f"{i}. {one_ref(k)}" for i, k in enumerate(order, 1))


FIGS = [
    ("fig1_corpus_rules.png", "Figure 1",
     "Percentage of Cochrane reviews called robust by each of ten rules, with corrected inputs (blue circles, 95% intervals from resampling reviews, n = 463) and with the shipped loader (orange open diamonds, n = 473).",
     "Dot plot, one row per rule. Inverse-variance pooling is far to the right at about 89 per cent. Any specification significant is about 65, the reference REML Wald analysis and the single-dataset method about 53, at least half of specifications significant about 50, the median limits about 48, Bonferroni any about 46, the reference with a Hartung-Knapp interval about 42, the mixture interval about 38, and at least 95 per cent of specifications significant about 31. Shipped-loader values lie a few points to the left of the corrected values except for inverse-variance pooling, where they coincide."),
    ("fig2_coverage_clean.png", "Figure 2",
     "Coverage of the true mean by nominal 95% intervals in the clean scenario (true mean 0), by number of studies, for three values of the between-study variance. The grey band is plus or minus 1.96 Monte Carlo standard errors around 0.95 (1,000 replications).",
     "Three panels with six lines. Inverse-variance pooling lies between about 0.18 and 0.46 in every panel. The mixture-interval and reference Hartung-Knapp lines are close to each other, near 1.0 at three studies and about 0.94 to 0.97 from ten studies. The reference Wald and single-dataset lines are lower, with the single-dataset line falling to about 0.78 at five studies when the variance is 0.10."),
    ("fig3_coverage_scenarios.png", "Figure 3",
     "Coverage of the true mean (between-study variance 0.02, true mean 0) in the clean, outlier and selective-reporting scenarios, by number of studies.",
     "Three panels. In the clean panel all methods except inverse-variance pooling are between 0.9 and 1. In the outlier and selective-reporting panels all lines fall as the number of studies rises; at 40 studies the mixture-interval line is at about 0.81 and 0.84 and the reference Hartung-Knapp line at about 0.76 and 0.86. Inverse-variance pooling stays below 0.4 throughout."),
    ("fig4_type1_scenarios.png", "Figure 4",
     "Proportion of runs called robust when the true mean is 0 (between-study variance 0.02), by number of studies and scenario, for the interval rules and the three counting rules. The grey line is 0.05.",
     "Three panels. Inverse-variance pooling is at 0.6 to 0.9 in all. Any specification significant is at 0.1 to 0.8. The mixture-interval, reference Hartung-Knapp and 95 per cent rules stay near or below 0.05 in the clean panel and rise with the number of studies in the outlier and selective-reporting panels, the 95 per cent rule least."),
]


def figures_md():
    return "\n\n".join(f"**{num}.** {legend}\n\n*Alt text:* {alt}" for name, num, legend, alt in FIGS)


def add_runs(par, text):
    for piece in re.split(r"(\*\*.+?\*\*|`.+?`|\*Alt text:\*)", text):
        if not piece:
            continue
        if piece.startswith("**"):
            par.add_run(piece[2:-2]).bold = True
        elif piece.startswith("`"):
            par.add_run(piece[1:-1]).font.name = "Consolas"
        elif piece == "*Alt text:*":
            par.add_run("Alt text:").italic = True
        else:
            par.add_run(piece)


def docx(md):
    doc = Document()
    st = doc.styles["Normal"]
    st.font.name, st.font.size = "Calibri", Pt(11)
    for s in ("Title", "Heading 1", "Heading 2"):
        doc.styles[s].font.color.rgb = RGBColor(0, 0, 0)
    doc.styles["Title"].font.size = Pt(18)
    sec = doc.sections[0]
    sec.page_width, sec.page_height = Inches(8.27), Inches(11.69)
    sec.left_margin = sec.right_margin = sec.top_margin = sec.bottom_margin = Inches(1)
    lines, i = md.split("\n"), 0
    while i < len(lines):
        line = lines[i]
        if not line.strip():
            i += 1
            continue
        if line.startswith("|"):
            block = []
            while i < len(lines) and lines[i].startswith("|"):
                block.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
                i += 1
            block = [block[0]] + block[2:]
            t = doc.add_table(rows=len(block), cols=len(block[0]))
            t.style = "Table Grid"
            for r, row in enumerate(block):
                for c, text in enumerate(row):
                    par = t.cell(r, c).paragraphs[0]
                    add_runs(par, text)
                    for run in par.runs:
                        run.font.size = Pt(8.5)
                        if r == 0:
                            run.bold = True
            header = OxmlElement("w:tblHeader")
            header.set(qn("w:val"), "true")
            t.rows[0]._tr.get_or_add_trPr().append(header)
            doc.add_paragraph()
            continue
        m = re.match(r"!\[(.*)\]\((.*)\)$", line)
        if m:
            shape = doc.add_picture(str(ROOT / m.group(2)), width=Inches(6.1))
            shape._inline.docPr.set("descr", m.group(1))
        elif line.startswith("# "):
            doc.add_heading(line[2:], 0)
        elif line.startswith("## "):
            doc.add_heading(line[3:], 1)
        elif line.startswith("### "):
            doc.add_heading(line[4:], 2)
        elif line.startswith("- "):
            add_runs(doc.add_paragraph(style="List Bullet"), line[2:])
        else:
            add_runs(doc.add_paragraph(), line)
        i += 1
    doc.core_properties.author = "Mahmood Ahmad"
    doc.core_properties.title = md.split("\n")[0][2:]
    doc.save(ROOT / "manuscript.docx")




def main():
    md = (ROOT / "code" / "manuscript_source.md").read_text(encoding="utf-8")
    for k, v in T.items():
        md = md.replace("{{%s}}" % k, v)
    for name, num, legend, alt in FIGS:
        md = md.replace(f"![{num}](figures/{name})", f"![{alt}](figures/{name})\n\n**{num}.** {legend}")
    md, order = number_citations(md)
    md = md.replace("## Figure legends and alt text\n\n{{FIGURES}}\n\n", "").replace("{{REFS}}", refs_md(order))
    assert "{{" not in md
    (ROOT / "manuscript.md").write_text(md, encoding="utf-8", newline="\n")
    docx(md)
    body = md.split("## Introduction")[1].split("## Abbreviations")[0]
    body = "\n".join(x for x in body.split("\n") if not x.startswith("|") and not x.startswith("**Table"))
    abstract = md.split("## Abstract")[1].split("## Introduction")[0]
    print("abstract words", len(abstract.split()), "body words", len(body.split()))


if __name__ == "__main__":
    main()
