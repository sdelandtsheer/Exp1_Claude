"""Build the manuscript PDF: fill the LaTeX template with the registered numbers, write the reference list from the
checked records, copy the figures and run pdflatex. Standard library only.

    python paper/build.py            # writes paper/build/manuscript.tex and reports/MANUSCRIPT.pdf
"""
from __future__ import annotations

import csv
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
BUILD = HERE / "build"
PARTS = ["00_front.tex", "10_intro.tex", "20_results.tex", "30_discussion.tex", "40_methods.tex", "50_back.tex"]
FIGURES = {"fig1": "results/E0/figures/fig1.png", "fig2": "results/E1/figures/fig2.png", "fig3": "results/E3/figures/fig3.png",
           "fig4": "results/R1/figures/fig_relabel.png", "fig5": "results/E3/figures/fig4.png", "fig6": "results/E4/figures/fig5.png",
           "fig7": "results/R2/figures/fig_power.png", "fig8": "results/E6/figures/fig6.png", "figS1": "results/E3/figures/figS1.png"}

# reference key -> DOI, in the order of first citation
REFS = [("kinsler", "10.1038/s41592-025-02968-w"), ("koblan", "10.1126/science.adx3800"), ("jia", "10.1016/j.stem.2026.05.017"),
        ("jones", "10.1038/s41588-026-02739-z"), ("bracht", "10.1101/2025.07.11.664452"), ("dhainaut", "10.1016/j.cell.2022.02.015"),
        ("zang", "10.1016/j.crmeth.2026.101600"), ("shafighi", "10.1093/bioinformatics/btag717"),
        ("zimmerman", "10.1038/s41467-021-21038-1"), ("squair", "10.1038/s41467-021-25960-2"), ("murphy", "10.1038/s41467-022-35519-4"),
        ("ospina", "10.1038/s41598-024-61758-0"), ("vasconcelos", "10.1186/s13059-025-03867-1"),
        ("mitchel", "10.1038/s41588-025-02497-4"), ("bilous", "10.1038/s41592-026-03089-8"),
        ("alexanderbloch", "10.1016/j.neuroimage.2018.05.070"), ("janesick", "10.1038/s41467-023-43458-x")]
JOURNAL = {"Nature Methods": "Nat. Methods", "Science": "Science", "Cell Stem Cell": "Cell Stem Cell", "Nature Genetics": "Nat. Genet.",
           "Cell": "Cell", "Cell Reports Methods": "Cell Rep. Methods", "Bioinformatics": "Bioinformatics",
           "Nature Communications": "Nat. Commun.", "Scientific Reports": "Sci. Rep.", "Genome Biology": "Genome Biol.", "NeuroImage": "NeuroImage"}
YEAR = {"10.1038/s41592-025-02968-w": 2026}       # year of the issue (volume 23); the record's year is that of online publication
FORBIDDEN = ["protocol", "not read in full", "agent", "deviation", "verdict", "fixed rule", "pre-specified flag", "spaceclones_project",
             "hand-over", "todo", "instrument check", r"\bgate", r"\bH[1-5]\b", r"\bE[0-7]\b", r"\b[DS][1-7]\b", "@"]


def tex_escape(s: str) -> str:
    for a, b in (("\\", r"\textbackslash{}"), ("%", r"\%"), ("&", r"\&"), ("_", r"\_"), ("#", r"\#"), ("−", "$-$"), ("×", r"$\times$"),
                 ("≤", r"$\le$"), ("–", "--"), ("’", "'"), ("‐", "-")):
        s = s.replace(a, b)
    return s


def load_numbers() -> dict:
    num = {}
    for r in csv.DictReader(open(PROJECT / "reports" / "claims.tsv"), delimiter="\t"):
        num[r["claim_id"]] = r["text"]
    for r in csv.DictReader(open(PROJECT / "reports" / "claims_revision.tsv"), delimiter="\t"):
        num["r:" + r["key"]] = r["text"]
    return num


def initials(name: str) -> str:
    """'Kip D. Zimmerman' -> 'Zimmerman, K. D.'"""
    parts = name.replace(".", ". ").split()
    last = parts[-1]
    first = parts[:-1]
    if len(parts) > 2 and parts[-2].lower() in ("de", "van", "von", "la", "le"):
        last, first = " ".join(parts[-2:]), parts[:-2]
    ini = " ".join("-".join(p[0] + "." for p in f.split("-") if p) for f in first if f.strip("."))
    return f"{last}, {ini}"


def bibliography() -> str:
    rec = json.load(open(PROJECT / "results" / "EL" / "references_checked.json"))
    out = [r"\begin{thebibliography}{99}", r"\small"]
    for key, doi in REFS:
        r = rec[doi]
        assert r["ok"] and not r["retracted"], doi
        au = r["authors"]
        if len(au) > 5:
            names = initials(au[0]) + " et al."
        elif len(au) == 1:
            names = initials(au[0])
        else:
            names = ", ".join(initials(a) for a in au[:-1]) + " \\& " + initials(au[-1])
        title = tex_escape(r["title"].rstrip("."))
        year = YEAR.get(doi, r["year"])
        url = r"\url{https://doi.org/" + doi + "}"
        if not r["journal"]:
            item = f"{names} {title}. Preprint at {url} ({year})."
        else:
            j = JOURNAL[r["journal"]]
            page = (r["page"] or "").replace("-", "--")
            item = f"{names} {title}. \\textit{{{j}}} \\textbf{{{r['volume']}}}, {page} ({year})."
        out.append(f"\\bibitem{{{key}}} {item}")
    out.append(r"\end{thebibliography}")
    return "\n".join(out)


def main() -> int:
    num = load_numbers()
    BUILD.mkdir(exist_ok=True)
    (BUILD / "figures").mkdir(exist_ok=True)
    for name, rel in FIGURES.items():
        shutil.copyfile(PROJECT / rel, BUILD / "figures" / f"{name}.png")
    tex = "\n".join((HERE / "tex" / p).read_text() for p in PARTS)
    used, missing = [], []

    def sub(m):
        k, point = m.group(1), bool(m.group(2))
        if k not in num:
            missing.append(k)
            return "??"
        used.append(k)
        v = num[k]
        return tex_escape(v.split(" (")[0] if point else v)        # ":pt" gives the estimate without its interval

    tex = re.sub(r"@(C\d{3}|r:[a-z0-9_]+)(:pt)?@", sub, tex)
    tex = tex.replace("%%BIBLIOGRAPHY%%", bibliography())
    if missing:
        print("unresolved numbers:", sorted(set(missing)))
        return 1
    # citations must first appear in the order of the reference list
    order = []
    for m in re.finditer(r"\\cite\{([^}]+)\}", tex):
        for k in m.group(1).split(","):
            if k.strip() not in order:
                order.append(k.strip())
    keys = [k for k, _ in REFS]
    if order != keys:
        print("citation order differs from the reference list:\n ", order, "\n ", keys)
        return 1
    body = tex[tex.index(r"\begin{document}"):]
    body = re.sub(r"\\(includegraphics|label|ref|cite|url|href)(\[[^\]]*\])?\{[^}]*\}", " ", body)
    bad = [(p, m.group(0)) for p in FORBIDDEN for m in re.finditer(p, body, flags=re.I if p[0] != "\\" else 0)]
    if bad:
        print("forbidden terms:", sorted(set(bad))[:40])
        return 1
    named = [w for w in ("claude", "anthropic", "sdelandtsheer", "exp1_") if w in tex.lower()]
    if named:
        print("names that must not appear:", named)
        return 1
    (BUILD / "manuscript.tex").write_text(tex)
    for _ in range(3):
        r = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "manuscript.tex"], cwd=BUILD, capture_output=True, text=True)
        if r.returncode:
            print(r.stdout[-3000:])
            return 1
    log = (BUILD / "manuscript.log").read_text(errors="replace")
    warn = [l for l in log.splitlines() if "Overfull" in l or "undefined" in l.lower() or "Missing character" in l]
    print("LaTeX warnings:", len(warn))
    for l in warn[:25]:
        print("  ", l[:150])
    shutil.copyfile(BUILD / "manuscript.pdf", PROJECT / "reports" / "MANUSCRIPT.pdf")
    with open(PROJECT / "reports" / "claims_paper.tsv", "w") as f:
        f.write("key\ttext\n")
        for k in sorted(set(used)):
            f.write(f"{k}\t{num[k]}\n")
    words = len(re.sub(r"\\[a-zA-Z]+|[{}$]", " ", body).split())
    print(f"numbers used: {len(set(used))}; words in the document body (approx.): {words}; pages:", re.search(r"Output written on .*?\((\d+) pages", log).group(1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
