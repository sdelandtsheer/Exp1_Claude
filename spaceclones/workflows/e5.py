"""E5: re-examination of published clone-level analyses (protocol section 8).

A study runs only if its dataset was admitted with clone labels and per-cell expression. In the recorded
run none of D1-D4 met that condition, so E5 records why and summarises the published SpaceBar score
tables, which are the only clone-level results that could be read.
"""
from __future__ import annotations

import json

import pandas as pd

from spaceclones.config import DATA, RESULTS, outdir


def spacebar_published_tables() -> dict:
    """Summary of the per-gene clone and space scores published with SpaceBar (tables only; no per-cell data).

    A gene is "called" by the rule of the paper's Fig. 2 legend: score >= 2 and Bonferroni-adjusted empirical
    p < 0.01. For each section with both tables: how many genes are called clonal, how many of those are also
    called spatial, and the rank correlation of the two scores across genes.
    """
    from scipy.stats import spearmanr

    d = DATA / "raw" / "D1" / "SpatialBarcodes" / "extractedData" / "in_vivo"
    pairs = {"section_1 (focal)": ("clone_scores_25cellspercluster.csv", "space_scores_25rings_barcoded.csv"),
             "roi_1": ("other_rois/clone_scores_roi_1_25cellspercluster.csv", "other_rois/space_scores_roi_1_25rings_barcoded.csv"),
             "run2_roi_2": ("other_rois/clone_scores_run2_roi_2_25cellspercluster.csv", "other_rois/space_scores_run2_roi_2_25rings_barcoded.csv"),
             "run2_roi_3": ("other_rois/clone_scores_run2_roi_3_25cellspercluster.csv", "other_rois/space_scores_run2_roi_3_25rings_barcoded.csv")}
    out = {}
    for sec, (fc, fs) in pairs.items():
        if not ((d / fc).exists() and (d / fs).exists()):
            continue
        c, s = pd.read_csv(d / fc).set_index("gene"), pd.read_csv(d / fs).set_index("gene")
        s = s.reindex(c.index)
        call = lambda x: (x["score"] >= 2) & (x["p_val"] * len(x) < 0.01)
        cc, sc = call(c), call(s).fillna(False)
        rho = spearmanr(c["score"], s["score"], nan_policy="omit")
        out[sec] = {"n_genes": int(len(c)), "n_clone_called": int(cc.sum()), "n_space_called": int(sc.sum()),
                    "n_clone_called_also_space_called": int((cc & sc).sum()), "clone_only_genes": sorted(c.index[cc & ~sc].tolist()),
                    "spearman_clone_vs_space_score": float(rho.statistic), "spearman_p": float(rho.pvalue),
                    "top_clone_gene": str(c["score"].idxmax()), "top_space_gene": str(s["score"].idxmax())}
    return out


def run(cfg: dict) -> dict:
    adm = pd.read_csv(RESULTS / "admission.tsv", sep="\t").set_index("dataset")
    tab = outdir("E5")
    rows = []
    for study, ds in (("SpaceBar", "D1"), ("PEtracer", "D2"), ("SPACE-seq", "D3"), ("KP-Tracer", "D4")):
        r = adm.loc[ds]
        ok = str(r["status"]).startswith("admitted") and "no_expression" not in str(r["flags"])
        rows.append({"study": study, "dataset": ds, "admitted_with_clone_labels_and_expression": bool(ok),
                     "fidelity": "not_run", "reason": str(r["reason"]) if not ok else ""})
    pd.DataFrame(rows).to_csv(tab / "fidelity.tsv", sep="\t", index=False)
    pd.DataFrame(columns=["study", "call", "p_original_null", "p_selected_null", "changed", "orthogonal_validation"]).to_parquet(tab / "calls.parquet")
    pub = spacebar_published_tables()
    (tab / "spacebar_published_tables.json").write_text(json.dumps(pub, indent=1))
    return {"status": "skipped", "note": "no study had an admitted dataset with clone labels and per-cell expression", "spacebar_tables": {k: [v["n_clone_called"], v["n_clone_called_also_space_called"]] for k, v in pub.items()}}
