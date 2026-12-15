"""E6: positive controls in real data (protocol section 8), on the Perturb-map lesions of D6.

Known effect (from the paper's abstract): a fibroblast-rich stroma around Tgfbr2-knockout lesions, measured as
a higher summed expression of Col1a1, Col1a2, Col3a1, Dcn and Lum in the spots of knockout lesions than in
those of control lesions.

An exploratory extension, not part of the protocol's E6, tests every lesion against the other tumour spots
of its section for all selected genes, with the naive permutation test and with the geometry-preserving nulls.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats as sps

from spaceclones import clones as cl
from spaceclones import io, nulls, prep, stats
from spaceclones.config import DATA, outdir

import e2
import e4

STROMAL = ["Col1a1", "Col1a2", "Col3a1", "Dcn", "Lum"]


def run(cfg: dict, selected: str | None) -> dict:
    sel = selected or "N4"
    lesion_rows, gene_rows = [], []
    for p in sorted((DATA / "processed" / "D6").glob("*.h5ad")):
        a = io.read_section(p)
        pr = prep.prepare(a, cfg, e2.section_rng(cfg, p))
        S = e4.Section(pr, cfg, np.random.default_rng([cfg["seed"], 606, e2.hash_name(p.stem) % (2**31)]))
        genes_all = np.asarray(a.var_names)
        cols = [int(np.flatnonzero(genes_all == g)[0]) for g in STROMAL if (genes_all == g).any()]
        s = np.asarray(a.X[pr.el_idx][:, cols].sum(1))
        score = stats.normalise(s, pr.totals)[:, 0].astype(np.float64)
        lab = a.obs["clone_id"].astype(object).to_numpy()[pr.el_idx]
        Ysc = np.c_[pr.Y, score]                              # last column: the stromal score
        mu = Ysc.mean(0)
        for name in pd.unique(lab[pd.notna(lab)]):
            clone = np.flatnonzero(lab == name)
            if len(clone) < 10:
                continue
            obs = Ysc[clone].mean(0)
            # naive: permutation among tumour spots
            N, P = len(lab), cfg["n_perm_t2"]
            null = np.array([Ysc[S.rng.choice(N, len(clone), replace=False)].mean(0) for _ in range(P)])
            p0 = (1 + (np.abs(null - mu) >= np.abs(obs - mu) - 1e-12).sum(0)) / (P + 1)
            ref2 = nulls.reference_means(_refs(clone, pr, S, rotate=True), Ysc)
            ref3 = nulls.reference_means(_refs(clone, pr, S, rotate=False), Ysc)
            ref1 = nulls.reference_means(cl.gen_fpp(pr.adj, len(clone), S.B, S.rng), Ysc)
            pn = {"N0": p0,
                  "N1": nulls.mc_two_sided(obs, ref1) if len(ref1) >= 50 else np.full(len(obs), np.nan),
                  "N2": nulls.mc_two_sided(obs, ref2) if len(ref2) >= 50 else np.full(len(obs), np.nan),
                  "N3": nulls.mc_two_sided(obs, ref3) if len(ref3) >= 50 else np.full(len(obs), np.nan)}
            p4, ctrl = e4.n4_with_controls(clone, pr, S.rng)
            if ctrl is not None:
                diff = Ysc[clone] - Ysc[ctrl]
                sd = diff.std(0, ddof=1)
                t = np.where(sd > 0, diff.mean(0) / (sd / np.sqrt(len(clone))), 0.0)
                pn["N4"] = 2 * sps.t.sf(np.abs(t), len(clone) - 1)
            else:
                pn["N4"] = np.full(len(obs), np.nan)
            row = {"section": pr.name, "lesion": str(name), "knockout": str(name).rsplit("_", 1)[0].split("-")[0], "n_spots": int(len(clone)),
                   "stromal_score_mean": float(obs[-1]), "stromal_score_other_tumour": float(np.delete(score, clone).mean()),
                   "n_ref_N2": int(len(ref2)), "n_ref_N3": int(len(ref3))}
            for k, v in pn.items():
                row[f"p_score_{k}"] = float(v[-1])
                q = stats.bh(v[None, :-1])[0]
                row[f"genes_bh05_{k}"] = int(np.nansum(q < 0.05))
                row[f"genes_p05_{k}"] = int(np.nansum(v[:-1] < 0.05))
            row["n_genes_tested"] = int(len(obs) - 1)
            lesion_rows.append(row)
    les = pd.DataFrame(lesion_rows)
    tab = outdir("E6")
    les.to_csv(tab / "lesions.tsv", sep="\t", index=False)
    ko, ctl = les[les["knockout"] == "Tgfbr2"], les[les["knockout"].str.startswith("KP")]
    ret = []
    if len(ko) >= 1 and len(ctl) >= 2:
        u = sps.mannwhitneyu(ko["stromal_score_mean"], ctl["stromal_score_mean"], alternative="greater") if len(ko) >= 2 else None
        ret.append({"control": "D6 Tgfbr2 knockout lesions, stromal score", "evaluable": True, "n_knockout_lesions": int(len(ko)), "n_control_lesions": int(len(ctl)),
                    "mean_score_knockout": float(ko["stromal_score_mean"].mean()), "mean_score_control": float(ctl["stromal_score_mean"].mean()),
                    "lesion_level_p_one_sided": float(u.pvalue) if u is not None else float("nan"),
                    "naive_significant_share": float((ko["p_score_N0"] <= 0.05).mean()),
                    "selected_null": sel, "retained_share": float((ko[f"p_score_{sel}"] <= 0.05).mean()),
                    **{f"retained_share_{k}": float((ko[f"p_score_{k}"] <= 0.05).mean()) for k in ("N1", "N2", "N3", "N4")}})
    else:
        ret.append({"control": "D6 Tgfbr2 knockout lesions, stromal score", "evaluable": False, "retained_share": float("nan"), "selected_null": sel})
    ret.append({"control": "D5 xenograft, two cell lines", "evaluable": False, "retained_share": float("nan"), "selected_null": sel,
                "reason": "per-bead cell-line labels exist only in .rds files, which are not loaded"})
    pd.DataFrame(ret).to_csv(tab / "retention.tsv", sep="\t", index=False)
    return {"n_lesions": int(len(les)), "n_tgfbr2": int(len(ko)), "n_control": int(len(ctl))}


def _refs(clone, pr, S, rotate):
    return cl.gen_transplant([cl.make_template(pr.xy[clone], pr.unit)], pr.xy, pr.tree, pr.unit, S.B, S.rng, rotate=rotate, max_placements=20000)
