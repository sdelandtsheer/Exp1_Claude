"""References of protocol section 15, parsed from SPACECLONES_PROJECT.md.

The manuscript may cite only these works (plus papers found by the literature check, cited for their abstract
and marked for human checking). Each entry keeps its "(not read in full)" mark.
"""
from __future__ import annotations

import re

from .config import REPO

_ENTRY = re.compile(r"^(\d+)\. (.+?) \[([^\]]+)\]\((https://doi\.org/[^)]+)\)(.*)$")


def load() -> dict[str, dict]:
    text = (REPO / "SPACECLONES_PROJECT.md").read_text()
    sec = text[text.index("## 15. Annotated references"):text.index("## Appendix A.")]
    refs = {}
    for line in sec.splitlines():
        m = _ENTRY.match(line)
        if m:
            n, citation, key, doi, rest = m.groups()
            refs[key] = {"n": int(n), "citation": citation.strip(), "doi": doi, "not_read_in_full": "(not read in full)" in rest,
                         "preprint": "bioRxiv" in citation}
    return refs


class Citations:
    """Collects the works actually cited and prints the reference list."""

    def __init__(self):
        self.refs = load()
        self.used: list[str] = []

    def __call__(self, *keys: str) -> str:
        out = []
        for k in keys:
            if k not in self.refs:
                raise KeyError(f"'{k}' is not in protocol section 15")
            if k not in self.used:
                self.used.append(k)
            out.append(f"[{k}]({self.refs[k]['doi']})" + (" (not read in full)" if self.refs[k]["not_read_in_full"] else ""))
        return "; ".join(out)

    def listing(self) -> str:
        lines = []
        for i, k in enumerate(sorted(self.used, key=lambda k: self.refs[k]["n"]), 1):
            r = self.refs[k]
            lines.append(f"{i}. {r['citation']} [{k}]({r['doi']})." + (" (not read in full)" if r["not_read_in_full"] else ""))
        return "\n".join(lines)
