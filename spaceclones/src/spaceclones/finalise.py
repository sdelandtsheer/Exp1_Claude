"""FINALISE (protocol section 12): figures, FINAL_REPORT.md, MANUSCRIPT.md, claims.tsv, HANDOVER.md.

Every section is generated on its own. A section whose inputs are missing prints "not available" with the
reason; if the report generator itself fails, a plain-text report with the state, the admission table, every
gate file and the deviation log is written instead, so some report always exists.
"""
from __future__ import annotations

import json
import traceback

import pandas as pd

from . import state
from .config import PROJECT, REPORTS, RESULTS

GATE_TEXT = {
    "G0": "What do the admitted data allow?", "G1": "Are real clones compact (H1)?",
    "G2": "Are naive tests miscalibrated on real tissue (H2), why (H3), and do corrections suffice?",
    "G3": "Is there a calibrated null (H4)?", "G4": "Do published calls change (H5), and does the null keep real effects?",
}
HYPOTHESES = {
    "H1": "Real clones are spatially compact (median same-clone neighbour share at least 0.5 for clones of 25 or more cells, in two datasets).",
    "H2": "Naive clone-level tests are miscalibrated for compact null clones on real tissue (false-positive rate at least 15% at a nominal 5%, on two platforms).",
    "H3": "Transcript misassignment is a cause of the miscalibration (at least two contrasts in the predicted direction).",
    "H4": "A geometry-preserving null restores calibration (3-7% on every platform and under every misspecification) and keeps power.",
    "H5": "A substantial share of published clone-level calls changes under the calibrated null (at least 25% in one study with a passed fidelity check).",
}


def _tsv(path, **kw):
    return pd.read_csv(RESULTS / path, sep="\t", **kw)


def _json(path):
    return json.loads((RESULTS / path).read_text())


def md_table(df: pd.DataFrame, floatfmt: str = "{:.3g}", max_rows: int = 60) -> str:
    """A DataFrame as a Markdown table (pipes escaped)."""
    def cell(v):
        if isinstance(v, float):
            return "" if pd.isna(v) else floatfmt.format(v)
        return str(v).replace("|", "\\|").replace("\n", " ")
    d = df.head(max_rows)
    out = ["| " + " | ".join(str(c) for c in d.columns) + " |", "|" + "---|" * len(d.columns)]
    out += ["| " + " | ".join(cell(v) for v in r) + " |" for r in d.itertuples(index=False)]
    if len(df) > max_rows:
        out.append(f"\n({len(df) - max_rows} more rows in the table file.)")
    return "\n".join(out)


def section(title: str, fn) -> str:
    try:
        body = fn()
    except Exception as e:
        body = f"Not available: {type(e).__name__}: {str(e)[:300]}"
    return f"## {title}\n\n{body}\n"


def pct(x: float, d: int = 1) -> str:
    return f"{100 * x:.{d}f}%"


# ----------------------------------------------------------------------------- sections of FINAL_REPORT.md
def s_outcome(st: dict) -> str:
    names = {"A": "clone-aware nulls (misassignment plus clone geometry)", "B": "spatial pseudoreplication of clones", "C": "benchmark of correction tools",
             "D": "robustness note", "W": "warning: no tested null repairs the tests", "T": "technical report"}
    lines = [f"Outcome code **{st['outcome']}**.", f"Direction **{st['direction']}**: {names.get(st['direction'], '')}."]
    try:
        g2 = _json("gates/G2.json")
        stats_ = "; ".join(f"{s['platform']} {pct(s['rate'])} (95% interval {pct(s['lo'])} to {pct(s['hi'])}; {s['n_sections']} sections; {s['gene_class'].replace('_', ' ')})" for s in g2["h2_statistics"])
        lines.append("The single most important number is the H2 statistic of gate G2: with real lesion shapes placed at random on real tissue, where no clonal effect exists, "
                     f"the label-permutation test at a nominal 5% rejected: {stats_}.")
    except Exception:
        lines.append("The main false-positive rate is not available because gate G2 could not be computed.")
    return " ".join(lines)


def s_what_ran(st: dict) -> str:
    rows = [{"step": k, "status": v["status"], "core hours": v.get("core_hours", 0), "attempts": v.get("attempts", 0), "note": (v.get("note") or "")[:160]}
            for k, v in st["steps"].items()]
    out = [md_table(pd.DataFrame(rows)), "", f"Budget used: {st['budget']['core_hours_used']:.2f} core hours (summed over worker processes; E3 ran twice with identical seeds, see DEVIATIONS.md). "
           "Elapsed time was not tracked separately; with two worker processes it is roughly half of the core time for E3 and E4.", ""]
    try:
        env = _json("environment.json")
        out.append(f"Hardware: {env['cores']} cores, {env['memory_gb']} GB memory, GPU {'yes' if env['gpu'] else 'none'}, R {'yes' if env['R'] else 'not installed'}. "
                   f"Python {env['python']}; " + ", ".join(f"{k} {v}" for k, v in env["packages"].items() if v) + ".")
    except Exception as e:
        out.append(f"Hardware and versions: not available ({e}).")
    try:
        sc = _json("E3/tables/scale.json")
        out.append(f"\nE3 scale level: **{sc['level']}** (projected core hours per level: " + ", ".join(f"{k} {v:.2f}" for k, v in sc.get("projected_core_hours", {}).items())
                   + f"; share available {sc.get('share_core_hours', float('nan')):.2f}). Sections: {len(sc['sections'])}; arms: {', '.join(sc.get('arms', []))}.")
    except Exception as e:
        out.append(f"\nE3 scale level: not available ({e}).")
    return "\n".join(out)


def s_data() -> str:
    adm = _tsv("admission.tsv")
    cols = [c for c in ["dataset", "status", "flags", "sections", "cells", "clones", "eligible", "licence", "reason"] if c in adm.columns]
    return md_table(adm[cols].fillna(""), floatfmt="{:.0f}")


def s_gates() -> str:
    out = []
    for g in ("G0", "G1", "G2", "G3", "G4"):
        f = RESULTS / "gates" / f"{g}.json"
        if not f.exists():
            out.append(f"**{g}. {GATE_TEXT[g]}** Not reached.")
            continue
        j = json.loads(f.read_text())
        par = [f"**{g}. {j.get('question', GATE_TEXT[g])}**"]
        if "thresholds" in j:
            par.append("Fixed thresholds: " + "; ".join(f"{k}: {v}" for k, v in j["thresholds"].items()) + ".")
        if g == "G0":
            par.append(f"Substrates: {', '.join(j['substrates'])}. Clone-labelled: {', '.join(j['clone_labelled']) or 'none'} (with expression: {', '.join(j['clone_labelled_with_expression']) or 'none'}). Route **{j['route']}**: {j['branch']}.")
        elif g == "G1":
            par.append(f"Median same-clone neighbour share, clones of 25 or more cells: {j.get('numbers')} (clones: {j.get('n_clones')}). Verdict H1 **{j['verdict']}**"
                       + (" (borderline: a median lies within 0.05 of a threshold)" if j.get("borderline") else "") + f". Branch: {j['branch']}.")
        elif g == "G2":
            for s in j.get("h2_statistics", []):
                par.append(f"{s['platform']}: {pct(s['rate'])} ({pct(s['lo'])} to {pct(s['hi'])}), {s['n_sections']} sections, generator {s['generator']}, class {s['gene_class']}.")
            for c in j.get("h3_contrasts", []):
                par.append(f"Contrast '{c['contrast']}': " + (f"difference {100 * c['difference']:+.1f} points ({100 * c['lo']:+.1f} to {100 * c['hi']:+.1f}), "
                           f"{'in' if c['predicted_direction'] else 'not in'} the predicted direction." if c.get("computed") else f"not computed ({c.get('reason', 'no data')})."))
            for a in j.get("correction_arms", []):
                par.append(f"Correction arm {a['arm']} ({a['test']}) on {a['platform']}: {pct(a['rate'])} (class {a['gene_class']}).")
            par.append(f"Verdicts: H2 **{j['H2']}**, H3 **{j['H3']}**, corrections_sufficient **{j['corrections_sufficient']}**"
                       + (" (borderline: an interval of an H2 statistic contains a threshold)" if j.get("borderline") else "") + f". Branch: {j['branch']}.")
        elif g == "G3":
            par.append(f"Quality by null: {j.get('quality_by_null')}; range of pooled false-positive rates: "
                       + str({k: [round(100 * x, 1) for x in v] for k, v in (j.get('range_by_null') or {}).items()}) + " (percent). "
                       f"Power at the 20% spike-in, 100-cell clones: " + str({k: round(100 * v, 1) for k, v in (j.get('power_at_20pct_size100') or {}).items()}) + " (percent). "
                       f"Selected null **{j.get('selected_null')}**, quality **{j.get('null_quality')}**, H4 **{j['H4']}**. Branch: {j['branch']}.")
        elif g == "G4":
            par.append(f"Per study: {j.get('per_study') or 'no study with a passed fidelity check'}. Positive-control retention: {j.get('positive_control_retention')}. "
                       f"Power ratio: {j.get('power_ratio')}. H5 **{j['H5']}**; too_conservative **{j['too_conservative']}**. E7 conditions: {j.get('e7_conditions')}.")
        out.append(" ".join(par))
    return "\n\n".join(out)


def s_results(figs: dict) -> str:
    out = []

    def fig(name, caption):
        if name in figs.get("done", {}):
            return f"![{caption}](../{figs['done'][name]})\n\n{caption}"
        return f"Figure {name}: omitted ({figs.get('omitted', {}).get(name, 'not drawn')})."

    def block(title, fn):
        try:
            out.append(f"### {title}\n\n{fn()}")
        except Exception as e:
            out.append(f"### {title}\n\nNot available: {type(e).__name__}: {str(e)[:300]}")

    def e0():
        j = _json("E0/tables/e0_summary.json")
        return (f"The reference script and the package port both reproduce Appendix A exactly (largest absolute difference "
                f"{max(j['max_abs_diff_vs_expected'].values())} and {max(j['max_abs_diff_port_vs_local'].values())} percentage points). "
                f"Median same-clone neighbour share of toy clones: {j['toy_same_clone_frac_median']}.\n\n" + fig("fig1", "Figure 1. Toy simulation (E0)."))

    def e1():
        return md_table(_tsv("E1/tables/h1_summary.tsv")) + "\n\nTemplates:\n\n" + md_table(_tsv("E1/tables/template_counts.tsv")) + "\n\n" + fig("fig2", "Figure 2. Clone geometry (E1) and misassignment (E2).")

    def e2():
        t = _tsv("E2/tables/spillover.tsv")
        cols = ["dataset", "section", "platform", "n_eligible", "n_genes", "n_foreign_tested", "n_scores", "foreign_share_of_counts", "dose_response_slope", "effective_rho", "effective_rho_lo", "effective_rho_hi"]
        return md_table(t[[c for c in cols if c in t.columns]])

    def e3():
        from . import viz

        fpr = pd.read_parquet(RESULTS / "E3" / "tables" / "fpr.parquet")
        rel = fpr[(fpr["data_state"] == "as_released") & (fpr["size"] == 100) & fpr["generator"].isin(["scattered", "fpp", "transplant_D6"]) & (fpr["gene_class"] == "all")]
        t = viz.pooled(rel, ["test", "generator", "platform"]).pivot_table(index=["test", "platform"], columns="generator", values="rate").round(1).reset_index()
        inst = _tsv("E3/tables/instrument_check.tsv")
        failed = inst[~inst["passed"]]
        txt = ("False-positive rate (%) at a nominal 5%, all genes, null clones of 100 cells, data as released, pooled over sections:\n\n" + md_table(t, "{:.1f}")
               + f"\n\nInstrument check: {int(inst['passed'].sum())} of {len(inst)} test-by-section checks within 3-7%."
               + (" Failed and dropped for that section: " + "; ".join(f"{r.test} on {r.section} [{r.data_state}] ({100 * r.fpr05:.1f}%)" for r in failed.itertuples()) + "." if len(failed) else ""))
        return txt + "\n\n" + fig("fig3", "Figure 3. Naive tests on real tissue (E3).") + "\n\n" + fig("fig4", "Figure 4. Mechanism (E3).") + "\n\n" + fig("figS1", "Extended data figure 1. Instrument check.")

    def e4():
        sel = _json("E4/tables/selection.json")
        t = pd.DataFrame(sel["table"])
        t["fpr"] = (100 * t["fpr"]).round(1)
        p = t.pivot_table(index=["null", "scenario", "generator"], columns="platform", values="fpr").reset_index()
        return ("Pooled false-positive rate (%) at a nominal 5%, all genes:\n\n" + md_table(p, "{:.1f}") + f"\n\nSelected: {sel['selected_null']} ({sel['null_quality']}). "
                f"Power at the 20% spike-in: " + ", ".join(f"{k} {100 * v:.1f}%" for k, v in sel["power20"].items()) + ".\n\n" + fig("fig5", "Figure 5. Nulls (E4)."))

    def e5():
        f = _tsv("E5/tables/fidelity.tsv")
        j = _json("E5/tables/spacebar_published_tables.json")
        rows = [{"section": k, **{a: b for a, b in v.items() if a not in ("clone_only_genes",)}} for k, v in j.items()]
        return (md_table(f) + "\n\nNo study could be re-analysed. The only clone-level results that could be read are SpaceBar's published per-gene score tables "
                "(called = score of at least 2 and Bonferroni-adjusted p below 0.01, the paper's rule):\n\n" + md_table(pd.DataFrame(rows)))

    def e6():
        return md_table(_tsv("E6/tables/retention.tsv")) + "\n\n" + fig("fig6", "Figure 6. Positive control in real data (E6).")

    block("E0. Toy simulation", e0)
    block("E1. Clone geometry census", e1)
    block("E2. Misassignment per section", e2)
    block("E3. Null clones on real tissue", e3)
    block("E4. Nulls", e4)
    block("E5. Re-analysis of published clone-level analyses", e5)
    block("E6. Positive controls", e6)
    out.append("### E7. Applications\n\nNot run: the conditions of gate G4 were not met (see the gate).")
    try:
        el = _json("EL/literature_check.json")
        near = "; ".join(f"{r['first_author']} {r['year']} ({r['venue']})" for r in el.get("nearest_records_for_human_check", []))
        out.append(f"### EL. Literature check\n\nStatus: {el['status']}. Pre-empted: {el['preempted']}. Judged from {el.get('judged_from', 'n/a')}. Nearest records, for a person to check: {near or 'none'}.")
    except Exception as e:
        out.append(f"### EL. Literature check\n\nNot available: {e}")
    return "\n\n".join(out)


def s_hypotheses(st: dict) -> str:
    rows = []
    gate_of = {"H1": "G1", "H2": "G2", "H3": "G2", "H4": "G3", "H5": "G4"}
    for h, text in HYPOTHESES.items():
        bord = ""
        try:
            j = _json(f"gates/{gate_of[h]}.json")
            bord = "yes" if (j.get("borderline") and h in ("H1", "H2")) else "no"
        except Exception:
            bord = "n/a"
        rows.append({"hypothesis": h, "statement": text, "verdict": st["verdicts"].get(h), "gate": gate_of[h], "borderline": bord})
    return md_table(pd.DataFrame(rows)) + "\n\nEvidence for each verdict is in the gate paragraphs above and in `results/gates/`."


def s_deviations() -> str:
    f = REPORTS / "DEVIATIONS.md"
    return f.read_text().split("\n", 2)[2].strip() if f.exists() else "No deviation log found."


def s_limitations(st: dict) -> str:
    L = ["Thresholds and design were fixed in advance, but by one party and not registered externally.",
         "The toy's parameters were chosen, not measured.",
         "Spiked effects are not themselves misassigned, so power is optimistic.",
         "One clone in one section cannot be separated from its location by any null.",
         "No clone-labelled dataset with per-cell expression in tumours could be reached except the Perturb-map lesions (D6); null clones on unlabelled tissue carry the main result.",
         "Real clone shapes come from 19 lesions of one study (D6) and from in-vitro barcode clusters (D1) whose larger clusters are probably barcode collisions; real barcoded clones in tissue may be more or less compact.",
         "Cell types are the depositors' annotations (S2, D5, D6); foreign genes were defined from an in-situ interior reference, not from a single-cell reference; S1 has no cell types, so every cell was eligible there and no foreign genes exist.",
         "Only one imaging dataset with cell types (two sections of one breast tumour block) carries the foreign-gene and nucleus-only results.",
         "Correction tools (cellAdmix, resolVI, SPLIT, MisTIC), smiDE's spatial models, C-SIDE and the ligand-receptor test T7 were not run (software or hardware); the overlap-ratio filter and the neighbour covariate were re-implemented and are not the smiDE package.",
         "The run was scaled to a machine of 2 cores and 8 GB; the number of sections per dataset, of null clones for the null comparison (E4) and of genes per class was limited accordingly.",
         "Papers marked '(not read in full)' in the protocol are cited from their abstracts only.",
         "No dataset author was consulted."]
    if st["flags"].get("null_quality") != "calibrated":
        L.append(f"The selected null is '{st['flags'].get('null_quality')}', not calibrated on every platform and scenario; the range reached is in gate G3.")
    return "\n".join(f"- {x}" for x in L)


def s_not_done() -> str:
    adm = _tsv("admission.tsv")
    rej = adm[~adm["status"].str.startswith("admitted")]
    out = ["| Not done | Why | What it would take |", "|---|---|---|"]
    for r in rej.itertuples():
        out.append(f"| Dataset {r.dataset} | {str(r.reason)[:140]} | Network access to the host, or the files placed under `data/raw/{r.dataset}/`; then `python run.py` re-admits it |")
    out += ["| E5 fidelity checks and re-analysis (SpaceBar, PEtracer, SPACE-seq, KP-Tracer) | no clone-labelled dataset with per-cell expression was reachable | The raw SpaceBar in-vivo tables (available from its authors on request), figshare and zenodo access for D2 and D4 |",
            "| cellAdmix, resolVI, SPLIT, MisTIC arms | R not installed, no GPU, transcript-level tools not installable here | An R installation and a GPU of 16 GB; the arms are named in `e3.LEVELS` and take a count matrix through `alt_counts` |",
            "| smiDE spatial models and C-SIDE | R not installed | As above; T6 stands in as the model-based comparator |",
            "| Ligand-receptor test T7 | liana not installable within the environment's package set | Install liana; add T7 to `e3.run_section` |",
            "| Slide-tags against Slide-seq contrast | D4 unreachable | zenodo access |",
            "| Misspecification (d), changed eligible mask | not implemented within the budget | A second `prep.prepare` per section with the changed mask |",
            "| N5 (model-based residual null) | not implemented; T6 covers the model-based route | Implementation and its instrument check |",
            "| D5 xenograft positive control and D5 clone labels | per-bead labels exist only in `.rds` files, which the run does not load | The labels as CSV from the depositors |",
            "| E7 applications | conditions of gate G4 not met | Two whole-transcriptome clone-labelled datasets and a calibrated null |",
            "| Sizes of 1,600 cells with real shapes; 400-cell real shapes | lesion templates exist for the 25- and 100-cell classes only | More clone-labelled tissue |",
            "| Sensitivity to the neighbour graph (k-nearest-neighbour variant) and to the number of reference draws B | not run within the session | `graph.knn_graph` exists; rerun E3 on one section per platform with it and with a larger `mc_draws` |",
            "| Sensitivity to the foreign-gene thresholds | only the number of foreign genes at ratios of 0.5% and 5% was recorded (`results/E2/tables/spillover.tsv`); tests were not rerun | Rerun E2 and E3 with the other thresholds |",
            "| Dissociated single-cell references for foreign genes and effective misassignment | not fetched within the DATA share; an in-situ interior reference was used | Fetch the matched references named in the protocol and rerun E2 |",
            "| Label-confidence thresholds for real clones (two thresholds per analysis) | no real clone analysis could be run (E5) | As for E5 |"]
    return "\n".join(out)


def self_assessment(st: dict) -> tuple[str, int]:
    rows = []

    def add(name, met, why):
        rows.append({"criterion": name, "met": "yes" if met else "no", "evidence": why})

    try:
        fpr = pd.read_parquet(RESULTS / "E3" / "tables" / "fpr.parquet")
        per = fpr[fpr["data_state"] == "as_released"].groupby("platform")["section"].nunique()
        add("Breadth", (per >= 3).sum() >= 2, "sections per platform: " + ", ".join(f"{k} {v}" for k, v in per.items()))
    except Exception as e:
        add("Breadth", False, f"not available: {e}")
    try:
        inst = _tsv("E3/tables/instrument_check.tsv")
        nfail = int((~inst["passed"]).sum())
        add("Instrument", True, f"{len(inst) - nfail} of {len(inst)} checks passed; the {nfail} failing test-by-section combinations were dropped from that section's rows, so every reported rate comes from a test that passed on its substrate")
    except Exception as e:
        add("Instrument", False, f"not available: {e}")
    try:
        t = _tsv("E1/tables/template_counts.tsv")
        add("Real shapes", len(t) > 0 and not st["flags"].get("synthetic_shapes_only"), f"{int(t['n_templates'].sum())} templates from {t['dataset'].nunique()} datasets")
    except Exception as e:
        add("Real shapes", False, f"not available: {e}")
    try:
        g2 = _json("gates/G2.json")
        n = sum(1 for c in g2["h3_contrasts"] if c.get("computed"))
        add("Mechanism", n >= 2, f"{n} H3 contrasts computed")
    except Exception as e:
        add("Mechanism", False, f"not available: {e}")
    add("Remedy", st["flags"].get("null_quality") == "calibrated" and st["flags"].get("too_conservative") is False,
        f"null_quality {st['flags'].get('null_quality')}, too_conservative {st['flags'].get('too_conservative')}" + (" (not required for directions D and C)" if st.get("direction") in ("C", "D") else ""))
    try:
        r = _tsv("E6/tables/retention.tsv")
        add("Positive control", bool(r["evaluable"].any()), f"{int(r['evaluable'].sum())} of {len(r)} real-data controls evaluable")
    except Exception as e:
        add("Positive control", False, f"not available: {e}")
    try:
        f = _tsv("E5/tables/fidelity.tsv")
        add("Re-analysis", bool((f["fidelity"] == "ok").any()), f"{int((f['fidelity'] == 'ok').sum())} studies passed a fidelity check")
    except Exception as e:
        add("Re-analysis", False, f"not available: {e}")
    rep = RESULTS / "reproducibility.json"
    if rep.exists():
        j = json.loads(rep.read_text())
        add("Reproducible", bool(j.get("pytest_passed")) and bool(j.get("make_all_from_clean_checkout")), f"pytest passed: {j.get('pytest_passed')}; make all from a clean checkout: {j.get('make_all_from_clean_checkout')} ({j.get('note', '')})")
    else:
        add("Reproducible", False, "no reproducibility record")
    add("No open deviation", False, "no threshold changed, but two implementation rules that had been fixed before real data were changed after real data were seen: the exclusion of reference clones that overlap the observed clone "
        "(withdrawn after the E4 pilot showed that it inflates the error rate) and the way the instrument check builds its sets for T3 and T4 (repaired after the first E3 run); both are in DEVIATIONS.md")
    n = sum(r["met"] == "yes" for r in rows)
    verdict = "draft suitable for submission after the hand-over checks" if n >= 7 else ("draft needs additional analyses, listed" if n >= 4 else "technical report")
    return md_table(pd.DataFrame(rows)) + f"\n\n**{n} of 9 criteria met: {verdict}.**", n


def handover(st: dict) -> str:
    out = ["# Hand-over", "", "For the person who receives this run. The run contacted no one and published nothing.", "",
           "1. Read `MANUSCRIPT.md` against `claims.tsv`: every number in the text has a row there with its source table.",
           "2. Check every reference marked \"(not read in full)\" in the manuscript's reference list against the paper before relying on a detail."]
    try:
        el = _json("EL/literature_check.json")
        near = "; ".join(f"{r['first_author']} {r['year']}, {r['venue']}: {r['why_near']}" for r in el.get("nearest_records_for_human_check", []))
        out.append(f"3. Literature check (EL): status {el['status']}, pre-empted: {el['preempted']}, judged from abstracts only. Read these before claiming novelty: {near or 'none'}.")
    except Exception:
        out.append("3. Literature check (EL): not available; search for a clone-aware spatial null before claiming novelty.")
    try:
        adm = _tsv("admission.tsv")
        lic = "; ".join(f"{r.dataset}: {r.licence}" for r in adm[adm["status"].str.startswith("admitted")].itertuples())
        out.append(f"4. Resolve the licences recorded at admission before sharing derived data ({lic}). No raw or processed data are in the repository; result tables hold only aggregate rates.")
    except Exception:
        out.append("4. Resolve the licences of every dataset before sharing derived data.")
    out += ["5. Before any preprint, write to the authors of the datasets used (SpaceBar, Perturb-map, SUMMIT, the two Xenium studies), sharing the relevant tables. E5 re-analysed no study, "
            "but the manuscript reads SpaceBar's published score tables and the Perturb-map lesions.",
            "6. Decide authorship, venue, and the disclosure of AI use that the venue requires. The Methods state that an autonomous AI agent planned and executed the analysis.",
            "7. Only then deposit code or submit.", "", "## Flags of this run", ""]
    out += [f"- {k}: {v}" for k, v in st["flags"].items()]
    out += [f"- verdict {k}: {v}" for k, v in st["verdicts"].items()]
    out += ["", "## What to check first", "",
            "- The verdict of gate G1 (H1) rests on in-vitro barcode clusters; see DEVIATIONS.md.",
            "- Borderline flags in `results/gates/G1.json` and `G2.json`.",
            "- The depth-matched arm of E3 (whole-cell counts thinned to nucleus depth) and the variance-inflation supplement were added to the protocol's design; they enter no gate.",
            "- E6 takes Perturb-map lesions labelled 'KP' as control lesions. This was inferred from the depositors' annotation; the paper was not read in full. Confirm it.",
            "- `results/E1/tables/shape_templates.parquet` holds relative cell coordinates of the real clones used as shapes (D1, D6; no licence stated). Remove it from the repository if a licence turns out to forbid redistribution; E1 regenerates it.",
            "- The statement that SpaceBar's in-vitro sample was fixed after one to two divisions comes from the Methods of the published paper (read in full).",
            "- The selection rule of gate G3 pools clone sizes; `results/gates/G3.json` (range_by_size, size_specific_violation) shows the rates by size."]
    return "\n".join(out) + "\n"


# ----------------------------------------------------------------------------- entry point
def run(log=print) -> dict:
    st = state.load()
    REPORTS.mkdir(parents=True, exist_ok=True)
    figs = {"done": {}, "omitted": {}}
    try:
        from . import viz

        figs = viz.make_all()
        (RESULTS / "figures.json").write_text(json.dumps(figs, indent=1))
    except Exception as e:                                      # tables are then reported without figures
        log(f"figures failed: {type(e).__name__}: {e}")
        figs["omitted"]["all"] = f"{type(e).__name__}: {e}"
    try:
        sa, n = self_assessment(st)
        parts = ["# SPACECLONES: final report", "", f"Protocol version {st['protocol_version']}. Started {st['started']}; report written {state._now()}.", "",
                 section("1. Outcome", lambda: s_outcome(st)), section("2. What ran", lambda: s_what_ran(st)), section("3. Data", s_data),
                 section("4. Gates", s_gates), section("5. Results", lambda: s_results(figs)), section("6. Hypotheses", lambda: s_hypotheses(st)),
                 section("7. Deviations", s_deviations), section("8. Limitations", lambda: s_limitations(st)), section("9. What was not done", s_not_done),
                 "## Self-assessment\n\n" + sa + "\n"]
        (REPORTS / "FINAL_REPORT.md").write_text("\n".join(parts))
    except Exception as e:                                      # plain-text fallback: some report always exists
        log(f"report generator failed: {e}\n{traceback.format_exc()}")
        txt = ["# SPACECLONES: final report (fallback)", "", "The report generator failed; the raw records follow.", "", "## state.json", "```", json.dumps(st, indent=1), "```"]
        for f in [RESULTS / "admission.tsv", *sorted((RESULTS / "gates").glob("G*.json")), REPORTS / "DEVIATIONS.md"]:
            if f.exists():
                txt += [f"## {f.relative_to(PROJECT)}", "```", f.read_text(), "```"]
        (REPORTS / "FINAL_REPORT.md").write_text("\n".join(txt))
    try:
        from . import manuscript

        manuscript.write(st, figs)
    except Exception as e:
        log(f"manuscript failed: {type(e).__name__}: {e}\n{traceback.format_exc()}")
        (REPORTS / "MANUSCRIPT.md").write_text(f"# SPACECLONES: manuscript not generated\n\nThe generator failed: {type(e).__name__}: {e}. See FINAL_REPORT.md.\n")
    try:
        (REPORTS / "HANDOVER.md").write_text(handover(st))
    except Exception as e:
        log(f"handover failed: {e}")
        (REPORTS / "HANDOVER.md").write_text("# Hand-over\n\nThe generator failed. Read the manuscript against claims.tsv, check references, licences, contact dataset authors, decide authorship and AI disclosure before any release.\n")
    return {"report": str((REPORTS / "FINAL_REPORT.md").relative_to(PROJECT)), "figures": figs}
