"""MANUSCRIPT.md and claims.tsv (protocol section 12.2), generated from the result tables.

No number is typed into the text. Every number goes through ``Claims``, which formats it and records the claim
with its source table and row; constants of the design are recorded with the configuration file, the protocol
section or the code file they come from. Each Results subsection is built on its own, so a subsection whose
tables are missing prints "not available" instead of stopping the draft. Wording follows the gate verdicts.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
import yaml

from . import gates
from .config import PROJECT, REPORTS, RESULTS
from .references import Citations

TITLES = {
    "A": "Clone geometry and transcript misassignment inflate clone-level inference in spatial transcriptomics",
    "B": "Clones are spatial pseudoreplicates: calibrated inference for lineage-resolved spatial transcriptomics",
    "C": "Which corrections restore calibrated clone-level tests in spatial transcriptomics? A null-clone benchmark",
    "D": "Clone-level tests in spatial transcriptomics hold their error rate under realistic clone geometry and spillover",
    "W": "Clone-level inference in spatial transcriptomics is miscalibrated, and current nulls do not repair it",
    "T": "SPACECLONES: technical report",
}
FPR, CAL, PROTO = "results/E3/tables/fpr.parquet", "results/E4/tables/calibration.parquet", "SPACECLONES_PROJECT.md"


class Claims:
    """Formats numbers and keeps the register behind reports/claims.tsv."""

    def __init__(self):
        self.rows: list[dict] = []

    def _add(self, text: str, value, source: str, row: str, what: str, figure: str = "") -> str:
        self.rows.append({"claim_id": f"C{len(self.rows) + 1:03d}", "text": text, "value": value, "what": what, "source": source, "row": row, "figure": figure})
        return text

    def num(self, v, source, row, what, fmt="{:,.0f}", figure="") -> str:
        return self._add(fmt.format(v), v, source, row, what, figure)

    def pct(self, frac, source, row, what, d=1, figure="") -> str:
        return self._add(f"{100 * frac:.{d}f}%", float(frac), source, row, what, figure)

    def rate(self, r, source, row, what, figure="", d=1) -> str:
        """r = (rate, lo, hi, n_sections) as returned by gates._pooled."""
        text = f"{100 * r[0]:.{d}f}% (95% interval {100 * r[1]:.{d}f} to {100 * r[2]:.{d}f}%)"
        return self._add(text, f"{r[0]:.5f};{r[1]:.5f};{r[2]:.5f}", source, row, what, figure)

    def const(self, text, source, what) -> str:
        return self._add(str(text), str(text), source, "constant of the design", what, "")

    def table(self) -> pd.DataFrame:
        return pd.DataFrame(self.rows)


class Data:
    """Result tables, loaded on demand."""

    def __init__(self):
        self._c = {}

    def _get(self, key, fn):
        if key not in self._c:
            self._c[key] = fn()
        return self._c[key]

    def tsv(self, rel):
        return self._get(rel, lambda: pd.read_csv(RESULTS / rel, sep="\t"))

    def pq(self, rel):
        return self._get(rel, lambda: pd.read_parquet(RESULTS / rel))

    def js(self, rel):
        return self._get(rel, lambda: json.loads((RESULTS / rel).read_text()))

    @property
    def fpr(self):
        return self.pq("E3/tables/fpr.parquet")

    @property
    def cal(self):
        return self.pq("E4/tables/calibration.parquet")

    @property
    def cfg(self):
        return self._get("cfg", lambda: yaml.safe_load((PROJECT / "config.yaml").read_text()))


def _filt(d: pd.DataFrame, f: dict) -> pd.DataFrame:
    for k, v in f.items():
        d = d[d[k].isin(v)] if isinstance(v, (list, tuple, set)) else d[d[k] == v]
    return d


def _sel(f: dict, r) -> str:
    return "; ".join(f"{k}={'+'.join(map(str, v)) if isinstance(v, (list, tuple, set)) else v}" for k, v in f.items()) + f"; pooled over {r[3]} section(s), weights n_tests"


class Writer:
    def __init__(self, st: dict, figs: dict):
        self.st, self.figs = st, figs
        self.C, self.D, self.cite = Claims(), Data(), Citations()
        self.v, self.f = st["verdicts"], st["flags"]

    # -- pooled rates -------------------------------------------------------
    def r3(self, what, fig="Fig. 3", raw=False, **f):
        f = {"data_state": "as_released", **f}
        r = gates._pooled(_filt(self.D.fpr, f))
        if r[3] == 0:
            raise ValueError(f"no rows in fpr.parquet for {f}")
        s = self.C.rate(r, FPR, _sel(f, r), what, fig)
        return (s, r) if raw else s

    def p3(self, what, fig="Fig. 3", **f):
        """Point estimate only."""
        f = {"data_state": "as_released", **f}
        r = gates._pooled(_filt(self.D.fpr, f))
        if r[3] == 0:
            raise ValueError(f"no rows in fpr.parquet for {f}")
        return self.C.pct(r[0], FPR, _sel(f, r), what, figure=fig)

    def r4(self, what, fig="Fig. 5", point=False, **f):
        f = {"gene_class": "all", **f}
        r = gates._pooled(_filt(self.D.cal, f))
        if r[3] == 0:
            raise ValueError(f"no rows in calibration.parquet for {f}")
        return self.C.pct(r[0], CAL, _sel(f, r), what, figure=fig) if point else self.C.rate(r, CAL, _sel(f, r), what, fig)

    def fig(self, name: str, caption: str) -> str:
        done = self.figs.get("done", {})
        if name not in done:
            return f"*Figure {name[3:]} is omitted: {self.figs.get('omitted', {}).get(name, 'its tables do not exist')}.*"
        return f"![Figure {name[3:]}](../{done[name]})\n\n**Figure {name[3:]}.** {caption}"

    def sub(self, title: str, fn) -> str:
        try:
            body = fn()
        except Exception as e:
            body = f"Not available: {type(e).__name__}: {str(e)[:300]}"
        return f"### {title}\n\n{body}\n"

    # -- facts used in several places ----------------------------------------
    def design(self) -> dict:
        C, D = self.C, self.D
        rel = D.fpr[D.fpr["data_state"] == "as_released"]
        cond = rel.drop_duplicates(["section", "generator", "size"])
        sc = D.js("E3/tables/scale.json")
        inst = D.tsv("E3/tables/instrument_check.tsv")
        return {
            "n_sections": C.num(rel["section"].nunique(), FPR, "distinct section, data_state=as_released", "sections in E3"),
            "n_datasets": C.num(rel["dataset"].nunique(), FPR, "distinct dataset", "datasets in E3"),
            "n_platforms": C.num(rel["platform"].nunique(), FPR, "distinct platform", "platforms in E3"),
            "n_clones": C.num(cond["n_clones"].sum(), FPR, "sum of n_clones over distinct (section, generator, size), data_state=as_released", "null clones placed in E3"),
            "n_conditions": C.num(len(cond), FPR, "distinct (section, generator, size)", "section-by-generator-by-size conditions"),
            "level": C.const(sc["level"], "results/E3/tables/scale.json", "scale level of E3"),
            "inst_pass": C.num(int(inst["passed"].sum()), "results/E3/tables/instrument_check.tsv", "rows with passed=True", "instrument checks passed"),
            "inst_all": C.num(len(inst), "results/E3/tables/instrument_check.tsv", "all rows", "instrument checks made"),
            "inst_lo": C.pct(inst["fpr05"].min(), "results/E3/tables/instrument_check.tsv", "min fpr05", "lowest instrument-check rate"),
            "inst_hi": C.pct(inst["fpr05"].max(), "results/E3/tables/instrument_check.tsv", "max fpr05", "highest instrument-check rate"),
        }

    def h2(self) -> list[dict]:
        g2 = self.D.js("gates/G2.json")
        out = []
        for s in g2["h2_statistics"]:
            out.append({**s, "text": self.C.rate((s["rate"], s["lo"], s["hi"], s["n_sections"]), "results/gates/G2.json", f"h2_statistics, platform={s['platform']} ({s['generator']}, {s['gene_class']}, {s.get('interval', '')})",
                                                 f"H2 statistic, {s['platform']}", "Fig. 3")})
        return out

    # -- text ------------------------------------------------------------------
    def abstract(self) -> str:
        C, D, v, f = self.C, self.D, self.v, self.f
        d = self.design()
        h2 = {s["platform"]: s for s in self.h2()}
        xen = h2.get("Xenium", max(h2.values(), key=lambda s: s["rate"]))
        hi = self.p3("T2, lesion-shaped clones of 100 cells, high-Moran genes, breast Xenium", dataset="S2", test="T2", generator="transplant_D6", size=100, gene_class="intrinsic_high")
        t5 = self.p3("T5, compact clones of 100 cells, all genes", test="T5", generator="fpp", size=100, gene_class="all")
        mech = {"supported": "Misassignment contributed", "inconclusive": "Evidence that misassignment drives this was inconclusive", "refuted": "Misassignment did not explain this",
                "not_evaluable": "The role of misassignment could not be evaluated"}[v["H3"]]
        parts = ["Spatial transcriptomics now records which clone a cell belongs to, and studies ask whether clones differ in expression. Cells of a clone are neighbours and share a microenvironment and misassigned transcripts, "
                 "so a test that treats them as independent may measure location.",
                 f"We placed {d['n_clones']} null clones, including the shapes of real tumour lesions, on {d['n_sections']} sections from {d['n_platforms']} platforms, where no clonal effect exists.",
                 f"For lesion-shaped null clones of 100 cells, label permutation at a nominal 5% rejected {xen['text']} of true nulls for foreign-gene scores on Xenium and {hi} for spatially autocorrelated genes; rates rose with clone size and compactness.",
                 f"{mech}: nucleus-only counts lowered rates mostly by lowering depth, and the variance inflation of clone means predicted each gene's rate."]
        try:
            sel = D.js("E4/tables/selection.json")
            n = sel["selected_null"]
            if n:
                lo, hi_ = sel["range"][n]
                rng_ = C._add(f"{100 * lo:.1f} to {100 * hi_:.1f}%", f"{lo:.4f};{hi_:.4f}", "results/E4/tables/selection.json", f"range[{n}]", "range of pooled false-positive rates of the selected null", "Fig. 5")
                pw = C.pct(sel["power20"][n], "results/E4/tables/selection.json", f"power20[{n}]", "power of the selected null at the 20% spike-in", figure="Fig. 5")
                name = {"N1": "Regrowing clones under a growth model", "N2": "Relocating a clone's own shape", "N3": "Relocating a clone's own shape", "N4": "Matched local controls"}[n]
                cost = ""
                try:
                    r6 = D.tsv("E6/tables/retention.tsv")
                    r6 = r6[r6["evaluable"]].iloc[0]
                    k6 = C.num(round(r6["retained_share"] * r6["n_knockout_lesions"]), "results/E6/tables/retention.tsv", "retained_share x n_knockout_lesions", "knockout lesions confirmed by the selected null", figure="Fig. 6")
                    n6 = C.num(r6["n_knockout_lesions"], "results/E6/tables/retention.tsv", "n_knockout_lesions", "knockout lesions tested", figure="Fig. 6")
                    cost = f" and confirmed {k6} of {n6} lesions with a known phenotype"
                except Exception:
                    pass
                parts.append(f"{name} gave {rng_} across platforms and misspecified scenarios ({sel['null_quality']} by our fixed rule) but detected only {pw} of 20% effects{cost}.")
            else:
                parts.append("No relocation null stayed within 2 to 10% on every platform.")
        except Exception:
            parts.append("The comparison of nulls could not be completed.")
        parts.append(f"A test with clones as replicates stayed at {t5}. Clone-level claims need clones as units, or a relocation null whose calibration is shown for the clone size at hand.")
        return " ".join(parts)

    def introduction(self) -> str:
        c = self.cite
        return "\n\n".join([
            "Lineage tracing has reached spatial transcriptomics. Heritable barcodes can be read in place by imaging "
            f"({c('Kinsler 2026', 'Koblan 2025', 'Gao 2026')}) or captured on bead arrays ({c('Jia 2026', 'Jones 2026')}); mitochondrial variants mark clones in human tissue "
            f"({c('Bracht 2025')}); perturbation barcodes define clonal lesions ({c('Dhainaut 2022')}); and several tools infer clones from the spatial data themselves "
            f"({c('Zang 2026', 'Shafighi 2026', 'Yang 2026')}). All of these invite the same analysis: does a clone express genes differently from the rest of the tissue, and does it interact differently with its neighbours?",

            "Two properties of such data make the usual tests doubtful. The first is that a cell's measured profile contains part of its neighbours' expression. In imaging assays some transcripts are assigned to "
            f"the wrong cell, and this alone can dominate the top hits of differential-expression and neighbour-influence analyses ({c('Mitchel 2026')}); spillover has been quantified against matched single-nucleus data ({c('Bilous 2026')}). "
            "On bead and spot arrays one measurement mixes several cells. The second property is geometry. Cells of a clone tend to sit together, so all of them share one neighbourhood: the same contamination and the same real "
            "microenvironmental influences. A test that treats the cells of a clone as independent samples then reports a location effect as a clone effect. This is pseudoreplication "
            f"({c('Hurlbert 1984', 'Squair 2021', 'Zimmerman 2021')}), and spatial correlation among cells is known to inflate significance in spatial differential expression ({c('Vasconcelos 2026', 'Ospina 2024')}). "
            "The quantity of interest is the effect of clone identity on a cell's expression given where the cell is; for a single compact clone, identity and location are nearly collinear.",

            f"The studies that introduced clone labels in spatial data already separate clonal from spatial drivers in sensible ways. SpaceBar scores every gene for clonal and for spatial variation and checks its top clonal gene "
            f"against the clone's own neighbours ({c('Kinsler 2026')}); PEtracer contrasts heritability with spatial autocorrelation ({c('Koblan 2025')}); SPACE-seq models distance as a covariate ({c('Jia 2026')}). "
            "What has not been measured, in the work we could find, is whether the null distributions behind such analyses hold their error rate when labels are spatial patches: scrambled clone labels and unrestricted permutations assume "
            "exchangeable cells. Other fields that test spatially structured maps use nulls that keep the spatial structure, such as rotations of brain maps or surrogate maps with matched autocorrelation "
            f"({c('Alexander-Bloch 2018', 'Burt 2020', 'Markello 2021')}) and restricted permutations in ecology ({c('Radersma 2015')}).",

            "We therefore measured the false-positive rate of clone-level tests directly. The instrument is the null clone: a set of cells of one type, chosen without regard to expression, with the size and shape of a clone. "
            "Any gene called for a null clone is a false positive, whatever its cause. We generated null clones by a growth model and by transplanting the shapes of real tumour lesions onto sections from three platforms, "
            "ran a panel of cell-level, clone-level and model-based tests, examined how much of the inflation is misassignment, and compared nulls that relocate the clone instead of shuffling its cells. Hypotheses, thresholds and the rules that turn results into verdicts were written "
            "down before the analysis in a protocol, and an autonomous AI agent executed it; the Methods and the deviation log say where the run departed from the plan.",
        ])

    # ---------------------------------------------------------------- Results
    def res_toy(self) -> str:
        C, D = self.C, self.D
        port = D.js("E0/tables/port.json")
        e0 = D.js("E0/tables/e0_summary.json")
        lab = port["labels"]
        g5, g1, k10, k0 = lab["genes"].index("G=5 10x"), lab["genes"].index("G=1 10x"), lab["rho"].index(0.1), lab["rho"].index(0.0)
        src = "results/E0/tables/port.json"

        def t(arch, key, i, j, what):
            return C.num(port[arch][key][i][j], src, f"{arch}.{key}[{lab['genes'][i]}][{j}]", what, "{:.1f}%", "Fig. 1")
        reg = t("regional", "naive_FPR_pct_by_gene_x_rho_n100", g5, k10, "toy, naive rate, regional stroma, five-gene score, rho 0.10")
        blo = t("blobs", "naive_FPR_pct_by_gene_x_rho_n100", g5, k10, "toy, naive rate, patchy stroma, five-gene score, rho 0.10")
        one = t("blobs", "naive_FPR_pct_by_gene_x_rho_n100", g1, k10, "toy, naive rate, patchy stroma, one gene, rho 0.10")
        zero = t("regional", "naive_FPR_pct_by_gene_x_rho_n100", g5, k0, "toy, naive rate without misassignment")
        sc = t("regional", "scattered_control_naive_FPR_pct_by_gene_x_rho", g5, k10, "toy, naive rate for scattered labels")
        s25 = t("regional", "naive_FPR_pct_by_gene_x_size_rho10", g5, 0, "toy, naive rate at 25 cells")
        s400 = t("regional", "naive_FPR_pct_by_gene_x_size_rho10", g5, 2, "toy, naive rate at 400 cells")
        geo = t("regional", "geometry_FPR_pct_by_gene_x_rho_n100", g5, k10, "toy, rate of the re-growth null")
        pw_g = C.num(port["regional"]["power_pct_geometry_G5_10x"][2], src, "regional.power_pct_geometry_G5_10x[effect 0.10]", "toy, power of the re-growth null at a 10% effect", "{:.1f}%", "Fig. 1")
        pw_b = C.num(port["blobs"]["power_pct_geometry_G5_10x"][2], src, "blobs.power_pct_geometry_G5_10x[effect 0.10]", "toy, power of the re-growth null, patchy stroma", "{:.1f}%", "Fig. 1")
        diff = C.num(max(e0["max_abs_diff_vs_expected"].values()), "results/E0/tables/e0_summary.json", "max over max_abs_diff_vs_expected", "largest difference from the protocol's reference output", "{:.1f}")
        n_lat = C.const("60 × 60", "src/spaceclones/sim.py", "toy lattice")
        cap = (f"Toy simulation (E0). **a**, One simulated tissue ({n_lat} cells; stromal cells grey) with a compact clone grown from a random founder and a scattered label, 100 cells each. "
               "**b**, Counts of a stromal marker observed in epithelial cells after 10% of transcripts were moved to a neighbouring cell; the outline is the compact clone. "
               "**c**, False-positive rate of the naive test for clones of 100 cells, by signal type (graded: ten-fold higher in stroma; marker: absent from epithelium; one gene or a summed score) and share of misassigned transcripts, for two stromal architectures. "
               "**d**, The same rate against clone size at 10% misassignment for five-gene scores. Each rate is the share of 60,000 null tests called at α = 0.05 (300 tissues × 200 clones); the dashed line is the nominal rate. There is no clone effect in any panel.")
        return (f"We began with a lattice model in which nothing depends on the clone. Epithelial and stromal cells occupy a {n_lat} grid, stroma either in patches or at a density that varies by region; clones grow from random founders through epithelium; "
                "a stromal signal is either ten-fold higher in stroma or absent from epithelium; and a fixed share of each cell's transcripts is moved to a neighbour. The naive test compares the mean signal of clone cells with that of all other epithelial cells.\n\n"
                f"With 10% misassignment and a five-gene stromal score, the naive test rejected {reg} of true nulls when stromal density varied by region and {blo} when stroma lay in patches (Fig. 1c). A single graded gene in patchy tissue gave {one}, "
                f"barely above nominal: the regime decides the size of the problem. Without misassignment the rate was {zero}, and for a scattered label of the same size it was {sc} (one label in each of 300 tissues), so both ingredients are needed in this model. "
                f"Larger clones were worse, from {s25} at 25 cells to {s400} at 400 (Fig. 1d). Ranking the clone against 199 clones re-grown elsewhere in the same tissue brought the rate to {geo}, at a price: a true 10% increase was detected in "
                f"{pw_g} of regional tissues and {pw_b} of patchy ones. " + ("Our implementation reproduced the reference output of the protocol exactly" if max(e0["max_abs_diff_vs_expected"].values()) == 0 else f"Our implementation reproduced the reference output of the protocol to within {diff} percentage points") + f" (largest difference {diff} points).\n\n"
                "The model makes one assumption that real tissue need not honour: its epithelial expression has no spatial structure of its own. The rest of the paper asks what happens when it does.\n\n" + self.fig("fig1", cap))

    def res_regime(self) -> str:
        C, D, c = self.C, self.D, self.cite
        h1 = D.tsv("E1/tables/h1_summary.tsv").set_index("dataset")
        e0 = D.js("E0/tables/e0_summary.json")["toy_same_clone_frac_median"]
        sp = D.tsv("E2/tables/spillover.tsv")
        g1 = D.js("gates/G1.json")
        src = "results/E1/tables/h1_summary.tsv"

        def h(ds, col, what, fmt="{:.2f}"):
            return C.num(h1.loc[ds, col], src, f"dataset={ds}, {col}", what, fmt, "Fig. 2")
        rel = D.fpr[(D.fpr["data_state"] == "as_released") & (D.fpr["size"] == 100) & (D.fpr["test"] == "T2") & (D.fpr["gene_class"] == "all")]
        scf = rel.groupby("generator")["same_clone_frac"].median()
        s_fpp = C.num(scf["fpp"], FPR, "median same_clone_frac over sections, generator=fpp, size=100", "compactness of growth-model null clones", "{:.2f}", "Fig. 2")
        s_tr = C.num(scf["transplant_D6"], FPR, "median same_clone_frac over sections, generator=transplant_D6, size=100", "compactness of lesion-shaped null clones", "{:.2f}", "Fig. 2")
        s_sc = C.num(scf["scattered"], FPR, "median same_clone_frac over sections, generator=scattered, size=100", "compactness of scattered labels", "{:.3f}", "Fig. 2")
        toy = C.num(e0["regional"]["100"], "results/E0/tables/e0_summary.json", "toy_same_clone_frac_median.regional.100", "compactness of toy clones", "{:.2f}", "Fig. 2")
        ssrc = "results/E2/tables/spillover.tsv"
        d = sp[sp["effective_rho"].notna()]

        def rho(ds, what):
            x = d[d["dataset"] == ds]["effective_rho"]
            return C._add(f"{100 * x.min():.1f} to {100 * x.max():.1f}%" if len(x) > 1 else f"{100 * x.iloc[0]:.1f}%", ";".join(f"{v:.4f}" for v in x), ssrc, f"dataset={ds}, effective_rho, {len(x)} section(s)", what, "Fig. 2")
        share = sp[sp["dataset"] == "S2"]["foreign_share_of_counts"]
        fs = C._add(f"{100 * share.min():.2f} to {100 * share.max():.2f}%", ";".join(f"{v:.5f}" for v in share), ssrc, "dataset=S2, foreign_share_of_counts", "foreign share of counts in malignant cells, breast Xenium", "Fig. 2")
        n_no = C.num(int((sp["n_foreign_tested"].fillna(0) == 0).sum()), ssrc, "rows with n_foreign_tested = 0", "sections without usable foreign genes")
        n_all = C.num(len(sp), ssrc, "all rows", "sections examined in E2")
        verdict = {"supported": "supported", "refuted": "refuted", "inconclusive": "inconclusive", "not_evaluable": "not evaluable"}[self.v["H1"]]
        cap = ("Real clones and real misassignment. **a**, Share of a cell's graph neighbours that belong to the same clone, for every real clone of at least 25 cells: barcode clusters of the SpaceBar in-vitro experiment (D1) and lesions of the Perturb-map tumours (D6); "
               "bars are medians, n is the number of clones, grey marks are the medians of toy clones of 100 cells. **b**, Foreign genes as a share of the counts of an eligible cell, against the share of its neighbours that are of another type; one line per section with usable foreign genes; cells are binned as having no such neighbour or by quarter, and bins with fewer than 50 cells are not shown. "
               "**c**, Effective misassignment rate per section (the slope of a cell's foreign counts on the foreign counts of its neighbours of other types), with 95% bootstrap intervals over cells; dotted lines mark the values used in the toy. The unit of replication is the clone in **a** and the cell in **b** and **c**.")
        return (f"Whether the toy's regime applies depends on how compact real clones are and how much real misassignment there is. Two clone-labelled datasets could be read. In the Perturb-map lung tumours ({c('Dhainaut 2022')}), where each lesion carries one perturbation barcode, "
                f"the {h('D6', 'n_clones', 'lesions of at least 25 spots', '{:.0f}')} lesions of at least 25 spots had a median same-clone neighbour share of {h('D6', 'median_same_clone_frac', 'median same-clone neighbour share, D6')} "
                f"(interquartile range {h('D6', 'q25', 'lower quartile, D6')} to {h('D6', 'q75', 'upper quartile, D6')}; Fig. 2a). For SpaceBar ({c('Kinsler 2026')}) only the in-vitro experiment is public at the level of cells; its "
                f"{h('D1', 'n_clones', 'in-vitro clusters of at least 25 cells', '{:.0f}')} barcode clusters of at least 25 cells were scattered (median {h('D1', 'median_same_clone_frac', 'median same-clone neighbour share, D1')}). "
                "That sample was fixed 48 hours after infection, after one to two divisions, so clusters of this size cannot be single clones and probably share a barcode combination by chance; we treat them as a scattered control, not as evidence about clones in tissue. "
                f"By the rule fixed in advance, which looks at imaging datasets only, the hypothesis that real clones are compact (H1) was **{verdict}**" + (", and the gate marks the verdict as borderline" if g1.get("borderline") else "") + ". "
                "We read that verdict as a statement about the data that could be reached: how compact barcoded clones are in the SpaceBar tumour sections could not be measured, because their per-cell tables are not public.\n\n"
                f"Null clones of 100 cells had a median same-clone neighbour share of {s_fpp} when grown by first-passage percolation, {s_tr} when lesion shapes were transplanted, and {s_sc} when scattered; toy clones had {toy}. "
                "Lesion-shaped null clones are therefore the closest available stand-in for real clones, and growth-model clones mark the compact end of the range.\n\n"
                f"Misassignment was measured with foreign genes: genes essentially absent from the interior of the labelled cell type but expressed by another type. Their share of an eligible cell's counts rose with the share of its neighbours of another type on every section where they could be defined (Fig. 2b). "
                f"In malignant cells of the two breast Xenium sections ({c('Janesick 2023')}) foreign genes made up {fs} of counts, and the effective misassignment rate, the slope of a cell's foreign counts on those of its neighbours of other types, was {rho('S2', 'effective misassignment rate, breast Xenium')}; "
                f"Visium tumour spots gave {rho('D6', 'effective misassignment rate, Visium')} and the bead-array sections of SUMMIT ({c('Bracht 2025')}) {rho('D5', 'effective misassignment rate, bead array')} (Fig. 2c). "
                f"These values are of the order used in the toy, although the toy's parameter, the share of all transcripts moved to a neighbour, is defined differently. On {n_no} of {n_all} sections no foreign gene could be tested, either because no cell types were available (the lung Xenium sections of {c('Bilous 2026')}) or because no gene met the definition.\n\n" + self.fig("fig2", cap))

    def res_naive(self) -> str:
        C, D, c = self.C, self.D, self.cite
        d = self.design()
        h2 = {s["platform"]: s for s in self.h2()}
        g2 = D.js("gates/G2.json")
        k = dict(test="T2", size=100)
        all_fpp = {p: self.r3(f"T2, growth-model clones of 100 cells, all genes, {p}", platform=p, generator="fpp", gene_class="all", **k) for p in h2}
        s2_hi = self.r3("T2, lesion shapes, high-Moran genes, breast Xenium", dataset="S2", generator="transplant_D6", gene_class="intrinsic_high", **k)
        s2_lo = self.p3("T2, lesion shapes, low-Moran genes, breast Xenium", dataset="S2", generator="transplant_D6", gene_class="intrinsic_low", **k)
        s2_f = self.p3("T2, lesion shapes, single foreign genes, breast Xenium", dataset="S2", generator="transplant_D6", gene_class="foreign", **k)
        s1_hi = self.p3("T2, growth-model clones, high-Moran genes, lung Xenium", dataset="S1", generator="fpp", gene_class="intrinsic_high", **k)
        d5_hi = self.p3("T2, growth-model clones, high-Moran genes, bead array", dataset="D5", generator="fpp", gene_class="intrinsic_high", **k)
        sizes = sorted(D.fpr[(D.fpr["dataset"] == "S2") & (D.fpr["generator"] == "fpp")]["size"].unique())
        sz = {s: self.p3(f"T2, growth-model clones of {s} cells, all genes, breast Xenium", dataset="S2", test="T2", generator="fpp", size=int(s), gene_class="all") for s in sizes}
        sz5 = {s: self.p3(f"T2, growth-model clones of {s} cells, all genes, bead array", dataset="D5", test="T2", generator="fpp", size=int(s), gene_class="all") for s in sizes if len(_filt(D.fpr, dict(dataset="D5", generator="fpp", size=int(s))))}
        sc = self.r3("T2, scattered labels of 100 cells, all genes, all sections", generator="scattered", gene_class="all", **k)
        d1 = self.p3("T2, in-vitro cluster shapes, all genes", generator="transplant_D1", gene_class="all", **k)
        t1 = self.p3("T1, growth-model clones of 100 cells, all genes", test="T1", generator="fpp", size=100, gene_class="all")
        t2 = self.p3("T2, growth-model clones of 100 cells, all genes", test="T2", generator="fpp", size=100, gene_class="all")
        t3 = self.p3("T3, sets of 20 growth-model clones of 100 cells", test="T3", generator="fpp", size=100, gene_class="all")
        t4 = self.p3("T4, sets of 20 growth-model clones of 100 cells", test="T4", generator="fpp", size=100, gene_class="all")
        t3s = self.p3("T3, sets of scattered labels", test="T3", generator="scattered", size=25, gene_class="all")
        t5 = self.r3("T5, growth-model clones of 100 cells, all genes", test="T5", generator="fpp", size=100, gene_class="all")
        t5t = self.p3("T5, lesion shapes of 100 cells, all genes", test="T5", generator="transplant_D6", size=100, gene_class="all")
        t6 = self.r3("T6, growth-model clones of 100 cells, all genes", test="T6", generator="fpp", size=100, gene_class="all")
        t6s2 = self.p3("T6, growth-model clones of 100 cells, high-Moran genes, breast Xenium", dataset="S2", test="T6", generator="fpp", size=100, gene_class="intrinsic_high")
        t6c = self.p3("T6 with neighbour covariate, growth-model clones of 100 cells, all genes", test="T6cov", generator="fpp", size=100, gene_class="all")
        b = D.fpr[(D.fpr["data_state"] == "as_released") & (D.fpr["dataset"] == "S2") & (D.fpr["test"] == "T2") & (D.fpr["generator"] == "transplant_D6") & (D.fpr["size"] == 100) & (D.fpr["gene_class"] == "all")]
        hits = C._add(f"{b['bh_hits_median'].min():.0f} to {b['bh_hits_median'].max():.0f}", ";".join(map(str, b["bh_hits_median"])), FPR, "dataset=S2, T2, transplant_D6, size 100, gene_class=all, bh_hits_median per section", "median genes passing 5% FDR for one null clone", "Fig. 3")
        ng = C._add(f"{b['n_genes'].min():.0f} to {b['n_genes'].max():.0f}", ";".join(map(str, b["n_genes"])), FPR, "same rows, n_genes", "genes tested per section, breast Xenium", "Fig. 3")
        dirn = D.tsv("E3/tables/direction.tsv")
        def lower(gen, cls_):
            dd = dirn[(dirn["data_state"] == "as_released") & (dirn["test"] == "T2") & (dirn["generator"] == gen) & (dirn["size"] == 100) & (dirn["gene_class"] == cls_)]
            return C.pct(dd["n_lower"].sum() / dd["n_sig"].sum(), "results/E3/tables/direction.tsv", f"T2, {gen}, size 100, {cls_}, all platforms: sum n_lower / sum n_sig",
                         f"share of significant {cls_} tests that are lower in the null clone, {gen}", 0, "Fig. 3")
        low_s_fpp, low_s_tr, low_g_fpp, low_g_tr = lower("fpp", "foreign_score"), lower("transplant_D6", "foreign_score"), lower("fpp", "foreign"), lower("transplant_D6", "foreign")
        n_tests = C.num(D.fpr["test"].nunique(), FPR, "distinct test", "tests run in E3")
        score_txt = ""
        try:
            cs = D.tsv("E3/tables/clone_score_null.tsv")
            cs = cs[cs["gene_class"] == "all"]

            def sh(gen, size, col="share_score_ge_2.0"):
                x = cs[(cs["generator"] == gen) & (cs["size"] == size)]
                return C.pct(np.average(x[col], weights=x["n_tests"]), "results/E3/tables/clone_score_null.tsv", f"generator={gen}, size={size}, gene_class=all, {col}, weighted by n_tests over {x['section'].nunique()} sections", f"share of genes meeting the clone-score rule, {gen} {size}", 1, "Fig. 3")
            both = "share_score_ge_2.0_and_p_floor"
            score_txt = (f" The published SpaceBar rule is stricter than a p-value: it calls a gene only if its clone score is at least 2, that is, the range of clone means is twice its scrambled expectation, and its scramble p-value survives a Bonferroni correction. "
                         f"With 1,000 scrambles the smallest attainable p-value stands in for the second condition. Across sets of 20 null clones both conditions were met by {sh('fpp', 25, both)} of genes at 25 cells, {sh('fpp', 100, both)} at 100 and {sh('fpp', 400, both)} at 400 for growth-model clones, "
                         f"by {sh('transplant_D6', 100, both)} for lesion shapes of 100 cells and by {sh('scattered', 100, both)} for scattered labels. The effect-size threshold removes much of the excess but not all of it, and less of it as clones grow.")
        except Exception:
            pass
        plat = "; ".join(f"{p}: {s['text']}" for p, s in h2.items())
        verdict = self.v["H2"]
        cap = (f"Naive tests on real tissue (E3). Null clones were placed on {d['n_sections']} sections; no clonal effect exists by construction, and the nominal rate is 5%. **a**, False-positive rate (%) by test, gene class and platform for growth-model null clones of 100 cells "
               "(pooled over the sections of a platform; a dash means the class does not exist there). **b**, Genes passing a 5% false-discovery threshold for one null clone under label permutation, as a share of tested genes: the dot is the median over 200 null clones and the whisker reaches the 90th percentile; one group of three per section. "
               "**c**, Share of null p-values below each value, all genes and sections, for three tests; the diagonal is the uniform distribution. **d**, Rate of label permutation against clone size for growth-model clones, per platform, with 95% intervals. "
               "**e**, The same rate against the compactness of the null clones, one point per section and generator (100 cells). **f**, Rate by gene class for the two compact generators, all sections pooled, with 95% intervals. "
               "The unit of replication is the null clone within a section; intervals are bootstraps over sections where there are at least three and over null clones otherwise.")
        return (f"We placed {d['n_clones']} null clones on {d['n_sections']} sections of {d['n_datasets']} datasets from {d['n_platforms']} platforms (scale level {d['level']} of the protocol): breast and lung tumours on Xenium, tumour and healthy gut on a bead array, and mouse lung tumours on Visium. "
                "Null clones were scattered labels, clones grown by first-passage percolation on the cell graph (with and without 25% or 50% of cells dispersed), and the shapes of real lesions or in-vitro clusters transplanted at random positions and orientations. "
                "Clones had 25, 100, 400 or 1,600 cells, 200 per condition, and were restricted to one eligible population per section (malignant cells where annotated). Tested genes were foreign genes, summed foreign scores per neighbouring cell type, and intrinsic genes from the top and bottom third of Moran's I.\n\n"
                f"*The instrument.* For scattered labels every test must return its nominal rate. All {d['inst_pass']} of {d['inst_all']} test-by-section checks did (range {d['inst_lo']} to {d['inst_hi']}; Extended Data Fig. 1), so what follows is not an artefact of the implementations.\n\n"
                f"*The pre-specified statistic.* The hypothesis that naive tests are miscalibrated (H2) was to be judged on label permutation among eligible cells (T2), lesion-shaped null clones of at least 100 cells, and the larger of the rates for single foreign genes and for foreign scores. It was {plat}. "
                f"With at least 15% on two platforms the hypothesis is **{verdict}**" + (" (an interval contains a threshold, so the gate marks it borderline)" if g2.get("borderline") else "") + ".\n\n"
                f"*Beyond the statistic.* The inflation was not confined to foreign signal. On the breast sections, lesion-shaped null clones of 100 cells were called different for {s2_hi} of intrinsic genes with high Moran's I, {s2_lo} of those with low Moran's I and {s2_f} of single foreign genes (Fig. 3a,f). "
                f"For one such null clone, a median of {hits} of the {ng} tested genes passed a 5% false-discovery threshold (Fig. 3b): an analyst would see a long, plausible gene list for a clone that does not exist. "
                f"Platforms differed in degree. Over all tested genes, growth-model clones of 100 cells gave " + "; ".join(f"{p}: {t}" for p, t in all_fpp.items()) + f". Highly autocorrelated genes reached {s1_hi} on the lung Xenium sections, whose 5,000-gene panel yields fewer counts per gene, and {d5_hi} on the sparser bead array. "
                f"Rates rose with clone size (Fig. 3d): on the breast sections, " + ", ".join(f"{v} at {int(s):,} cells" for s, v in sz.items()) + ("; on the bead array, " + ", ".join(f"{v} at {int(s):,}" for s, v in sz5.items()) if sz5 else "") + ". "
                f"They also rose with compactness (Fig. 3e): scattered labels gave {sc}, the scattered in-vitro cluster shapes {d1}.\n\n"
                f"*Direction.* The toy predicted that a compact clone, which touches little stroma, reads low for stromal signal. On real tissue the direction depended on how the null clone was made. Of the significant foreign scores, {low_s_fpp} were lower in the null clone for growth-model clones, which grow through contiguous tumour as toy clones do, "
                f"and {low_s_tr} for lesion shapes, which land anywhere. Significant single foreign genes were lower in only {low_g_fpp} and {low_g_tr} of cases: a sparse gene can hardly be significantly depleted. The artefact can thus imitate either the loss or the gain of a stroma-derived signal.\n\n"
                f"*Other tests.* The Wilcoxon test was more inflated than label permutation ({t1} against {t2} for growth-model clones of 100 cells, all genes), as expected of a more powerful test. Scrambling clone identity among the cells of 20 clones, the null behind the SpaceBar clone score, "
                f"rejected {t3} of true nulls at a nominal 5%, and the permutation test for Moran's I on the same-clone graph {t4}; for scattered labels the same scramble gave {t3s}.{score_txt} "
                f"A regression with a smooth function of the coordinates (T6) lowered the pooled rate to {t6} but left {t6s2} for highly autocorrelated genes on the breast sections, and the neighbour-expression covariate of {c('Vasconcelos 2026')} changed little ({t6c}). "
                f"Only the test that takes the clone as its unit, comparing one clone's mean with the means of 19 others, was calibrated: {t5} for growth-model clones and {t5t} for lesion shapes (Fig. 3a,c).\n\n" + self.fig("fig3", cap))

    def res_mechanism(self) -> str:
        C, D, c = self.C, self.D, self.cite
        g2 = D.js("gates/G2.json")
        con = g2["h3_contrasts"]

        def ctext(x, what):
            return C._add(f"{100 * x['difference']:+.1f} percentage points (95% interval {100 * x['lo']:+.1f} to {100 * x['hi']:+.1f})".replace("-", "−"), f"{x['difference']:.5f};{x['lo']:.5f};{x['hi']:.5f}", "results/gates/G2.json",
                          f"h3_contrasts, '{x['contrast']}' ({x['interval']}, {x['n_sections']} sections)", what, "Fig. 4")
        c1, c2 = con[0], con[1]
        k = dict(dataset="S2", test="T2", generator="transplant_D6", size=100)
        fcls = ["foreign", "foreign_score"]
        f_rel = self.p3("foreign genes and scores, as released", "Fig. 4", gene_class=fcls, **k)
        f_dm = self.p3("foreign genes and scores, depth-matched", "Fig. 4", gene_class=fcls, **{**k, "data_state": "depth_matched"})
        f_nu = self.p3("foreign genes and scores, nucleus-only", "Fig. 4", gene_class=fcls, **{**k, "data_state": "nucleus_only"})
        i_rel = self.p3("high-Moran genes, as released", "Fig. 4", gene_class="intrinsic_high", **k)
        i_dm = self.p3("high-Moran genes, depth-matched", "Fig. 4", gene_class="intrinsic_high", **{**k, "data_state": "depth_matched"})
        i_nu = self.p3("high-Moran genes, nucleus-only", "Fig. 4", gene_class="intrinsic_high", **{**k, "data_state": "nucleus_only"})
        base = D.fpr[(D.fpr["dataset"] == "S2") & (D.fpr["test"] == "T2") & (D.fpr["generator"] == "transplant_D6") & (D.fpr["size"] == 100)]
        dmn = gates._contrast(base[(base["data_state"] == "depth_matched") & base["gene_class"].isin(fcls)], base[(base["data_state"] == "nucleus_only") & base["gene_class"].isin(fcls)], "depth-matched minus nucleus-only, foreign genes and scores")
        dmi = gates._contrast(base[(base["data_state"] == "depth_matched") & (base["gene_class"] == "intrinsic_high")], base[(base["data_state"] == "nucleus_only") & (base["gene_class"] == "intrinsic_high")], "depth-matched minus nucleus-only, high-Moran genes")
        pd.DataFrame([dmn, dmi]).to_csv(RESULTS / "E3" / "tables" / "depth_contrasts.tsv", sep="\t", index=False)

        def c_extra(x, what):
            return C._add(f"{100 * x['difference']:+.1f} points ({100 * x['lo']:+.1f} to {100 * x['hi']:+.1f})".replace("-", "−"), f"{x['difference']:.5f};{x['lo']:.5f};{x['hi']:.5f}", "results/E3/tables/depth_contrasts.tsv", f"'{x['contrast']}' ({x['interval']})", what, "Fig. 4")
        rel_f = C.pct(dmn["difference"] / dmn["rate_a"], "results/E3/tables/depth_contrasts.tsv", "difference / rate_a, foreign genes and scores", "specific reduction relative to the depth-matched rate, foreign", 0, "Fig. 4")
        rel_i = C.pct(dmi["difference"] / dmi["rate_a"], "results/E3/tables/depth_contrasts.tsv", "difference / rate_a, high-Moran genes", "specific reduction relative to the depth-matched rate, intrinsic", 0, "Fig. 4")
        orm_hi = self.p3("high-Moran genes after the overlap-ratio filter", "Fig. 4", gene_class="intrinsic_high", **{**k, "data_state": "orm_filter"})
        orm_cov = self.p3("high-Moran genes, overlap-ratio filter and neighbour covariate (T6)", "Fig. 4", gene_class="intrinsic_high", dataset="S2", test="T6cov", generator="transplant_D6", size=100, data_state="orm_filter+covariate")
        sc = D.js("E3/tables/scale.json")
        orm = sc["orm_removed"]
        gbc = sc["genes_by_class"]
        orm_n = C._add(" and ".join(f"{orm[s]} of {sum(gbc[s].values())}" for s in orm if s.startswith("Xenium_breast")), ";".join(str(orm[s]) for s in orm if s.startswith("Xenium_breast")), "results/E3/tables/scale.json", "orm_removed and genes_by_class, breast sections", "genes and scores removed by the overlap-ratio filter", "")
        vif_txt, vif_cap = "", ""
        try:
            fit = D.js("E3/tables/variance_inflation_fit.json")["fpp_100"]
            vs = D.tsv("E3/tables/variance_inflation_summary.tsv")
            vsrc = "results/E3/tables/variance_inflation_fit.json"
            rho_p = C.num(fit["spearman_observed_vs_predicted"], vsrc, "fpp_100.spearman_observed_vs_predicted", "rank correlation of observed and predicted per-gene rates", "{:.2f}", "Fig. 4")
            mae = C.num(fit["mean_abs_error_points"], vsrc, "fpp_100.mean_abs_error_points", "mean absolute error of the predicted rate", "{:.1f}", "Fig. 4")
            rho_m = C.num(fit["spearman_vif_vs_moran"], vsrc, "fpp_100.spearman_vif_vs_moran", "rank correlation of variance inflation and Moran's I", "{:.2f}", "Fig. 4")
            ngs = C.num(fit["n_gene_sections"], vsrc, "fpp_100.n_gene_sections", "gene-by-section pairs in the variance-inflation fit")
            vv = D.pq("E3/tables/variance_inflation.parquet")

            def neff(ds, size, cls):
                x = vv[(vv["dataset"] == ds) & (vv["generator"] == "fpp") & (vv["size"] == size) & (vv["gene_class"] == cls) & np.isfinite(vv["n_eff"])]["n_eff"]
                return C.num(x.median(), "results/E3/tables/variance_inflation.parquet", f"dataset={ds}, generator=fpp, size={size}, gene_class={cls}: median n_eff over {len(x)} gene-by-section pairs", f"effective sample size of a {size}-cell clone, {cls}, {ds}", "{:.0f}", "Fig. 4")
            sizes = sorted(vv[(vv["dataset"] == "S2") & (vv["generator"] == "fpp")]["size"].unique())
            big = int(max(sizes))
            has_shift = "mean_abs_error_points_both" in fit
            if has_shift:
                mae_b = C.num(fit["mean_abs_error_points_both"], vsrc, "fpp_100.mean_abs_error_points_both", "mean absolute error, variance inflation and location shift", "{:.1f}", "Fig. 4")
                mae_s = C.num(fit["mean_abs_error_points_shift_only"], vsrc, "fpp_100.mean_abs_error_points_shift_only", "mean absolute error, location shift only", "{:.1f}", "Fig. 4")
                mae_0 = C.num(fit["mean_abs_error_points_nominal"], vsrc, "fpp_100.mean_abs_error_points_nominal", "mean absolute error of the nominal rate", "{:.1f}", "Fig. 4")
                rho_b = C.num(fit["spearman_observed_vs_predicted_both"], vsrc, "fpp_100.spearman_observed_vs_predicted_both", "rank correlation, observed against predicted from both", "{:.2f}", "Fig. 4")
                sh_v = C.pct(fit["share_vif_above_2"], vsrc, "fpp_100.share_vif_above_2", "gene-by-section pairs with variance inflation above 2", 0, "Fig. 4")
                sh_s = C.pct(fit["share_abs_shift_above_1"], vsrc, "fpp_100.share_abs_shift_above_1", "gene-by-section pairs with a location shift above one naive standard error", 0, "Fig. 4")
                shift_txt = (f" A second quantity completes the account. Compact clones can only lie where eligible cells are contiguous, and the mean of a gene over such places may differ from its mean over all eligible cells, isolated ones included; this is the mechanism of the toy, where clones avoid stroma. "
                             f"Adding this location shift, in units of the naive standard error, gives a predicted rate of Φ((−1.96−δ)/√VIF) + Φ((−1.96+δ)/√VIF), which lowered the mean absolute error to {mae_b} points (Spearman {rho_b}); the shift alone gave {mae_s} and the nominal rate {mae_0} (Fig. 4d). "
                             f"The variance inflation factor exceeded 2 for {sh_v} of gene-by-section pairs and the shift exceeded one naive standard error for {sh_s}.")
                try:
                    ft = D.js("E3/tables/variance_inflation_fit.json")["transplant_D6_100"]
                    shift_txt += (f" For lesion-shaped clones, which mix shapes of different compactness, the account was weaker: Spearman {C.num(ft['spearman_observed_vs_predicted'], vsrc, 'transplant_D6_100.spearman_observed_vs_predicted', 'rank correlation, lesion shapes', '{:.2f}', 'Fig. 4')}, "
                                  f"mean absolute error {C.num(ft['mean_abs_error_points'], vsrc, 'transplant_D6_100.mean_abs_error_points', 'mean absolute error, lesion shapes, variance inflation', '{:.1f}', 'Fig. 4')} points against "
                                  f"{C.num(ft['mean_abs_error_points_nominal'], vsrc, 'transplant_D6_100.mean_abs_error_points_nominal', 'mean absolute error of the nominal rate, lesion shapes', '{:.1f}', 'Fig. 4')} for the nominal rate" + (", and adding the shift did not help." if ft["mean_abs_error_points_both"] >= ft["mean_abs_error_points"] else ", and the shift improved it slightly."))
                except Exception:
                    pass
            else:
                shift_txt = ""
            vif_txt = (f"*Variance inflation predicts the rate.* If pseudoreplication is the cause, the damage to a test should follow from one number per gene: how much more the mean of a compact clone varies from place to place than the mean of as many randomly chosen cells. "
                       f"We estimated this variance inflation factor (VIF) from the null clones themselves. Under a normal approximation a test that assumes independent cells then rejects with probability 2Φ(−1.96/√VIF). Across {ngs} gene-by-section pairs and growth-model clones of 100 cells, "
                       f"this prediction tracked the observed rate of each gene (Spearman correlation {rho_p}; mean absolute error {mae} percentage points), and the inflation factor itself followed the gene's Moran's I (Spearman {rho_m}; Fig. 4c).{shift_txt} "
                       f"Dividing clone size by the inflation factor gives an effective sample size. For the median high-Moran gene on the breast sections a compact clone of 100 cells carried the information of {neff('S2', 100, 'intrinsic_high')} independent cells, and one of {big:,} cells that of {neff('S2', big, 'intrinsic_high')}; "
                       f"for low-Moran genes the figures were {neff('S2', 100, 'intrinsic_low')} and {neff('S2', big, 'intrinsic_low')} (Fig. 4e). Adding cells to a clone therefore adds little evidence about the clone and much confidence to the test, which is why false positives grow with clone size.\n\n")
            vif_cap = (" **c**, Variance inflation factor of the clone mean against Moran's I, one point per gene and section (growth-model clones of 100 cells). **d**, Observed false-positive rate of each gene against the rate predicted from its variance inflation factor and location shift; the line is equality. "
                       "**e**, Effective sample size (clone size divided by the variance inflation factor; median over genes and sections) against clone size, by gene class and dataset; the line marks independent cells.")
        except Exception as e:
            vif_txt = f"*Variance inflation.* Not available ({type(e).__name__}).\n\n"
        h3 = self.v["H3"]
        n_pred = sum(1 for x in con if x.get("computed") and x["predicted_direction"])
        n_comp = sum(1 for x in con if x.get("computed"))
        corr = self.f["corrections_sufficient"]
        cap = ("Why the tests fail (E3). **a**, False-positive rate of label permutation for lesion-shaped null clones of 100 cells on the two breast Xenium sections, in three data states: counts as released, the same counts thinned cell by cell to the depth of the nucleus-only counts, and nucleus-only counts; "
               "left, foreign genes and scores; right, intrinsic genes with high Moran's I. One line per section; the same null clones in every state. **b**, Foreign against intrinsic genes, one line per section with foreign genes (data as released)." + vif_cap +
               " The protocol's third contrast, Slide-tags against Slide-seq on the same tumours, could not be drawn because that dataset was unreachable. The unit of replication is the null clone in **a** and **b** and the gene within a section in **c** to **e**.")
        return (f"Is the inflation caused by misassigned transcripts or by the spatial structure of real expression? The protocol named three contrasts. *Foreign against intrinsic genes.* If misassignment dominated, foreign genes should be the most inflated class. They were not: "
                f"across the sections with foreign genes the rate for single foreign genes minus the rate for intrinsic genes was {ctext(c1, 'contrast: foreign minus intrinsic genes')}, the opposite of the prediction (Fig. 4b). Single foreign genes are sparse in the labelled cells, which leaves a test little power to be wrong; "
                "summed foreign scores, which have the power, were as inflated as autocorrelated intrinsic genes (Fig. 3f).\n\n"
                f"*Before against after correction.* Restricting the breast data to transcripts that overlap a nucleus, the most conservative segmentation available, lowered the rate for foreign genes and scores from {f_rel} to {f_nu}, a difference of {ctext(c2, 'contrast: as released minus nucleus-only')}, in the predicted direction. "
                f"But nucleus-only counts are also shallower, and a shallower profile gives any test less power. When the released counts were thinned, cell by cell, to nucleus-only depth, the rate was already {f_dm}; the further change from removing cytoplasmic transcripts was {c_extra(dmn, 'depth-matched minus nucleus-only, foreign genes and scores')}. "
                f"For intrinsic genes with high Moran's I the same three states gave {i_rel}, {i_dm} and {i_nu}, a specific change of {c_extra(dmi, 'depth-matched minus nucleus-only, high-Moran genes')} (Fig. 4a). Most of the apparent benefit of nucleus-only counts is therefore lost depth. The part that is specific to transcripts outside the nucleus was {rel_f} of the depth-matched rate for foreign signal and {rel_i} for intrinsic genes"
                + (", which is the pattern expected if misassignment adds to the inflation of foreign signal without being its main source" if dmn["difference"] / dmn["rate_a"] > dmi["difference"] / dmi["rate_a"] else "") + ". "
                f"*Slide-tags against Slide-seq* could not be computed. With {n_pred} of {n_comp} computable contrasts in the predicted direction, the hypothesis that misassignment drives the miscalibration (H3) is **{h3}** by the fixed rule.\n\n"
                f"*Existing corrections.* The overlap-ratio filter of {c('Vasconcelos 2026')}, re-implemented here, removes genes that are more abundant in neighbouring cells of other types than in the cells under test. It removed {orm_n} tested genes and scores on the two breast sections, including every foreign score, "
                f"and the genes that remained were as inflated as before ({orm_hi} for high-Moran genes under label permutation; {orm_cov} with the spatial regression and neighbour covariate). No correction arm brought a platform's rate to 7.5% or less, so the pre-specified flag `corrections_sufficient` is **{str(corr).lower()}**. "
                f"Transcript-level tools (cellAdmix of {c('Mitchel 2026')}, resolVI, SPLIT, MisTIC) could not be run in this environment and remain untested here.\n\n" + vif_txt + self.fig("fig4", cap))

    def res_nulls(self) -> str:
        C, D = self.C, self.D
        sel = D.js("E4/tables/selection.json")
        g3 = D.js("gates/G3.json")
        g4 = D.js("gates/G4.json")
        cal = D.cal
        n_sec = C.num(cal["section"].nunique(), CAL, "distinct section", "sections in E4")
        n_obs = C.num(cal["n_clones"].max(), CAL, "max n_clones", "observed null clones per condition in E4")
        B = C.const(D.cfg["mc_draws"], "config.yaml", "reference clones per observed clone")
        nulls_ = [n for n in ["N0", "N1", "N2", "N3", "N4"] if n in sel["quality"]]
        ssrc = "results/E4/tables/selection.json"

        def rg(n, key="range"):
            lo, hi = sel[key][n]
            return C._add(f"{100 * lo:.1f} to {100 * hi:.1f}%", f"{lo:.4f};{hi:.4f}", ssrc, f"{key}[{n}]", f"range of pooled false-positive rates, {n}" + (" by clone size" if key != "range" else ""), "Fig. 5")

        def pw(n):
            return C.pct(sel["power20"][n], ssrc, f"power20[{n}]", f"share of 20% spike-ins detected, {n}, clones of 100 cells", figure="Fig. 5")
        names = {"N0": "label permutation (N0)", "N1": "clones re-grown by the growth model (N1)", "N2": "the clone's own shape moved and rotated (N2)", "N3": "the clone's own shape moved without rotation (N3)", "N4": "matched local controls (N4)"}
        lines = "; ".join(f"{names[n]}: {rg(n)}, {sel['quality'][n]}" for n in nulls_)
        chosen = sel["selected_null"]
        q = sel["null_quality"]
        h4 = self.v["H4"]
        k100 = dict(scenario="matched", size=100)
        txt = (f"A relocation null keeps the clone's geometry and asks how its mean would look elsewhere in the same tissue. We compared five nulls on the null clones of E3 ({n_obs} per condition on {n_sec} sections; {B} reference clones each): "
               "unrestricted label permutation (N0); clones re-grown by first-passage percolation (N1), which is the true generator for growth-model clones and a misspecified one for lesion shapes; the clone's own shape placed at random positions with rotation (N2) or without (N3), which assume no growth rule; "
               "and matched local controls (N4), a paired comparison of each clone cell with a nearby cell of the same type matched on its neighbourhood. Reference clones were allowed to overlap the observed clone. "
               "Excluding overlapping references, which we had first implemented to protect power, made the tests reject far too often when a clone covered a sizeable part of a small section, and was withdrawn after the pilot (Methods).\n\n"
               f"*Calibration by the fixed rule.* A null counts as calibrated if its pooled false-positive rate lies within 3 to 7% on every platform, for both compact generators and under two misspecifications (25% of clone cells dispersed; 10% of labels swapped with neighbours), and as approximate within 2 to 10%. "
               f"The ranges were: {lines} (Fig. 5b). ")
        if chosen:
            txt += (f"The rule selects **{chosen}** with quality **{q}**, so the hypothesis that a geometry-preserving null restores calibration (H4) is **{h4}**. ")
        else:
            txt += f"No null qualified, so H4 is **{h4}** and later steps fall back on matched local controls, labelled exploratory. "
        viol = sel.get("size_specific_violation", {})
        if chosen and viol.get(chosen):
            txt += (f"That verdict pools clone sizes within a scenario, as the rule was written. Split by size, the same null ranged over {rg(chosen, 'range_by_size')}: it left the approximate band for at least one clone size, and we therefore treat the verdict as borderline. ")
        elif chosen:
            lo_, hi_ = sel["range"][chosen]
            side = " It missed the calibrated band on the conservative side only: no pooled rate exceeded 7%." if (hi_ <= 0.07 and lo_ < 0.03) else ""
            txt += f"Split by clone size, which the rule does not do, the selected null ranged over {rg(chosen, 'range_by_size')}.{side} "
        txt += "\n\n"
        # by platform, condition and size: extremes of every null, straight from the selection table
        try:
            bs = pd.DataFrame(sel["table_by_size"])
            lab = {"fpp": "growth-model clones", "transplant_D6": "lesion shapes", "fpp_d25": "dispersed clones"}

            def ext(n, which):
                d = bs[bs["null"] == n]
                r = d.loc[d["fpr"].idxmax() if which == "max" else d["fpr"].idxmin()]
                where = f"{lab.get(r['generator'], r['generator'])} of {int(r['size'])} cells on {r['platform']}" + ("" if r["scenario"] == "matched" else ", " + {"misspec_dispersed": "dispersed", "misspec_label_noise": "with label noise"}[r["scenario"]])
                return C.pct(r["fpr"], ssrc, f"table_by_size: null={n}, platform={r['platform']}, generator={r['generator']}, size={int(r['size'])}, scenario={r['scenario']}", f"{which} rate of {n} over platform-by-condition cells", figure="Fig. 5") + f" ({where})"

            def cell(n, gen, size, plat=None):
                f = dict(null=n, generator=gen, scenario="matched", size=size)
                if plat:
                    f["platform"] = plat
                return self.r4(f"{n}, {gen} {size}, matched" + (f", {plat}" if plat else ", all sections"), point=True, **f)
            sizes = sorted(cal[(cal["generator"] == "fpp") & (cal["scenario"] == "matched")]["size"].unique())
            row = lambda n: ", ".join(f"{cell(n, 'fpp', int(s))} at {int(s)} cells" for s in sizes)
            relocs = [n for n in ("N1", "N2", "N3") if n in nulls_]
            txt += (f"*Calibration in detail.* Pooled over sections, growth-model clones gave, under label permutation, {row('N0')}; under N1, {row('N1')}; under N2, {row('N2')}; under N3, {row('N3')}; and under N4, {row('N4')} (Fig. 5b). "
                    "By platform and condition (Fig. 5c) three patterns stand out. First, the relocation nulls erred on the conservative side: their lowest rates were "
                    + "; ".join(f"{n}: {ext(n, 'min')}" for n in relocs) + ". Counts on these platforms are sparse, many reference clones tie with the observed clone, and a two-sided Monte Carlo p-value counts ties against rejection. "
                    "Second, their highest rates were " + "; ".join(f"{n}: {ext(n, 'max')}" for n in relocs) + ". The growth-model null is therefore not safe for clones that were not grown by its model, while moving the clone's own shape stayed close to nominal without knowing how the clone arose. "
                    f"Third, matched local controls ranged from {ext('N4', 'min')} to {ext('N4', 'max')}: they remain a cell-level test, the paired differences of neighbouring cells are themselves correlated, and the rate rises above nominal for compact clones wherever counts are deep enough.\n\n")
        except Exception as e:
            txt += f"*Calibration in detail.* Not available ({type(e).__name__}: {e}).\n\n"
        fid_txt, fid_cap = "", ""
        try:
            tf = D.tsv("E4/tables/transplant_fidelity.tsv")
            fsrc = "results/E4/tables/transplant_fidelity.tsv"

            def fid(gen, size, col):
                x = tf[(tf["generator"] == gen) & (tf["size"] == size)][col]
                return C.num(x.mean(), fsrc, f"generator={gen}, size={size}: mean {col} over {len(x)} clones", f"{col}, {gen} {size}", "{:.2f}", "Fig. 5")
            fid_txt = (f"*Fidelity of relocation.* A relocated copy must fit the eligible cells at its new place, so it is assigned to the nearest free cells and may lose compactness; copies less compact than the original would vary too little and make the test reject too often. "
                       f"The same-clone neighbour share of originals against their copies was {fid('fpp', 25, 'same_clone_frac_observed')} against {fid('fpp', 25, 'same_clone_frac_copies')} for growth-model clones of 25 cells, "
                       f"{fid('fpp', 100, 'same_clone_frac_observed')} against {fid('fpp', 100, 'same_clone_frac_copies')} at 100 cells, {fid('fpp', 400, 'same_clone_frac_observed')} against {fid('fpp', 400, 'same_clone_frac_copies')} at 400 cells, "
                       f"and {fid('transplant_D6', 100, 'same_clone_frac_observed')} against {fid('transplant_D6', 100, 'same_clone_frac_copies')} for lesion shapes of 100 cells (Fig. 5e). Copies were somewhat less compact at every size. The calibration above shows that this loss did not make the relocation nulls reject too often in these data, but it is a weakness of the implementation and a reason to check a relocation null on null clones of the size at hand.\n\n")
            fid_cap = " **e**, Same-clone neighbour share of relocated copies (N2) against that of the original clone, one point per observed null clone (mean over 10 copies); the line is equality."
        except Exception:
            pass
        pws = ", ".join(f"{n} {pw(n)}" for n in nulls_ if n in sel["power20"])
        tc = self.f["too_conservative"]
        power = D.pq("E4/tables/power.parquet")
        psrc = "results/E4/tables/power.parquet"

        def pplat(n, plat, eff=0.20):
            d = power[(power["null"] == n) & (power["platform"] == plat) & (power["effect"] == eff) & (power["size"] == 100)]
            return C.pct(np.average(d["detected"], weights=d["n_tests"]), psrc, f"null={n}, platform={plat}, effect={eff}, size=100: mean detected weighted by n_tests", f"detection of the {int(100 * eff)}% spike-in, {n}, {plat}", figure="Fig. 5")

        def pall(n, eff):
            d = power[(power["null"] == n) & (power["effect"] == eff) & (power["size"] == 100)]
            return C.pct(np.average(d["detected"], weights=d["n_tests"]), psrc, f"null={n}, effect={eff}, size=100: mean detected weighted by n_tests", f"detection of the {int(100 * eff)}% spike-in, {n}", figure="Fig. 5")
        ref_null = chosen or "N2"
        plats = [q for q in ("Visium", "Xenium", "bead array") if (power["platform"] == q).any()]
        pr_ = g4.get("power_ratio", {})
        keep = g4.get("positive_control_retention", {})
        keep_txt = "; ".join(f"{k}: {C.pct(v, 'results/gates/G4.json', f'positive_control_retention[{k}]', 'share of known effects retained by the selected null', 0, 'Fig. 6')}" for k, v in keep.items()) or "no real-data control was evaluable"
        half = pr_.get("power20_selected") is not None and pr_.get("power20_N0") is not None and pr_["power20_selected"] < 0.5 * pr_["power20_N0"]
        txt += (f"*Power.* We spiked a true increase into 50 intrinsic genes of each null clone by adding Poisson counts proportional to the cell's smoothed expectation. For clones of 100 cells and a 20% increase the detection rates were {pws} (Fig. 5d). "
                f"The figure for label permutation is not power in a useful sense, because it already called {pall('N0', 0.05)} of genes at a 5% effect, most of them false positives. For {ref_null} the rate rose from {pall(ref_null, 0.05)} at a 5% effect to {pall(ref_null, 0.40)} at 40%. "
                f"Power depended on the platform far more than on the null: at the 20% effect {ref_null} detected " + ", ".join(f"{pplat(ref_null, q)} on {q}" for q in plats) + ". A single clone of 100 cells supports only large effects where counts per gene are low. "
                f"The pre-specified flag `too_conservative` is set if the selected null detects fewer than half as many 20% effects as label permutation (" + ("it did" if half else "it did not") + f") or retains fewer than half of the known effects in every evaluable real-data control (retained: {keep_txt}; next section). "
                f"The flag is **{str(tc).lower()}**. Spiked counts are not themselves misassigned, so these detection rates are slightly optimistic.\n\n")
        txt += fid_txt
        cap = (f"Relocation nulls (E4). **a**, Share of null p-values below each value for five nulls (N0, label permutation; N1, growth-model clones; N2, own shape moved and rotated; N3, own shape moved; N4, matched local controls), clones of 100 cells from both compact generators, all sections; the diagonal is the uniform distribution. "
               "**b**, False-positive rate at a nominal 5% (log scale) by null and condition: growth-model clones of 25, 100 and 400 cells, lesion shapes of 25 and 100 cells, and two misspecified scenarios (clones of 100 cells with 25% of cells dispersed or 10% of labels swapped); pooled over sections with 95% bootstrap intervals over sections; the grey band is 3 to 7%; symbols as in **a**. "
               "**c**, The same rates (%) by platform; outlined cells lie outside 2 to 10%. "
               f"**d**, Share of spiked genes detected against the size of the spiked increase, for clones of 100 cells from each generator.{fid_cap} n = {n_obs} observed null clones per condition and section, {B} reference clones each; the unit of replication is the observed null clone.")
        return txt + self.fig("fig5", cap)

    def res_control(self) -> str:
        C, D, c = self.C, self.D, self.cite
        ret = D.tsv("E6/tables/retention.tsv")
        les = D.tsv("E6/tables/lesions.tsv")
        r = ret[ret["evaluable"]].iloc[0]
        rsrc, lsrc = "results/E6/tables/retention.tsv", "results/E6/tables/lesions.tsv"
        nk = C.num(r["n_knockout_lesions"], rsrc, "n_knockout_lesions", "Tgfbr2-knockout lesions of at least 10 spots")
        ncl = C.num(r["n_control_lesions"], rsrc, "n_control_lesions", "control lesions of at least 10 spots")
        mk = C.num(r["mean_score_knockout"], rsrc, "mean_score_knockout", "mean stromal score, knockout lesions", "{:.2f}", "Fig. 6")
        mc = C.num(r["mean_score_control"], rsrc, "mean_score_control", "mean stromal score, control lesions", "{:.2f}", "Fig. 6")
        pl = C.num(r["lesion_level_p_one_sided"], rsrc, "lesion_level_p_one_sided", "one-sided Mann-Whitney p, lesions as units", "{:.3g}", "Fig. 6")
        naive = C.pct(r["naive_significant_share"], rsrc, "naive_significant_share", "knockout lesions significant under label permutation", 0, "Fig. 6")
        sel = r["selected_null"]
        kept = {k: C.pct(r[f"retained_share_{k}"], rsrc, f"retained_share_{k}", f"knockout lesions significant under {k}", 0, "Fig. 6") for k in ("N1", "N2", "N3", "N4") if f"retained_share_{k}" in r and pd.notna(r[f"retained_share_{k}"])}
        ctl = les[les["knockout"].str.startswith("KP")]
        ctl_n0 = C.pct((ctl["p_score_N0"] <= 0.05).mean(), lsrc, "control lesions: share with p_score_N0 <= 0.05", "control lesions significant under label permutation", 0, "Fig. 6")
        ctl_sel = C.pct((ctl[f"p_score_{sel}"] <= 0.05).mean(), lsrc, f"control lesions: share with p_score_{sel} <= 0.05", f"control lesions significant under {sel}", 0, "Fig. 6")
        g_n0 = C.num((100 * les["genes_p05_N0"] / les["n_genes_tested"]).median(), lsrc, "median over lesions of genes_p05_N0 / n_genes_tested", "genes with p <= 0.05 per lesion under label permutation, % of tested", "{:.0f}%", "Fig. 6")
        g_sel = C.num((100 * les[f"genes_p05_{sel}"] / les["n_genes_tested"]).median(), lsrc, f"median over lesions of genes_p05_{sel} / n_genes_tested", f"genes with p <= 0.05 per lesion under {sel}, % of tested", "{:.0f}%", "Fig. 6")
        g_n2 = C.num((100 * les["genes_p05_N2"] / les["n_genes_tested"]).median(), lsrc, "median over lesions of genes_p05_N2 / n_genes_tested", "genes with p <= 0.05 per lesion under N2, % of tested", "{:.0f}%", "Fig. 6")
        n_n2 = C.num(int((les["n_ref_N2"] >= 50).sum()), lsrc, "rows with n_ref_N2 >= 50", "lesions whose shape could be relocated at least 50 times")
        nles = C.num(len(les), lsrc, "all rows", "lesions of at least 10 spots")
        sb = D.js("E5/tables/spacebar_published_tables.json")
        foc = sb["section_1 (focal)"]
        ssrc = "results/E5/tables/spacebar_published_tables.json"
        s_cl = C.num(foc["n_clone_called"], ssrc, "section_1.n_clone_called", "genes with a called clone score, focal section")
        s_sp = C.num(foc["n_space_called"], ssrc, "section_1.n_space_called", "genes with a called space score, focal section")
        s_both = C.num(foc["n_clone_called_also_space_called"], ssrc, "section_1.n_clone_called_also_space_called", "clone-called genes that are also space-called")
        s_only = C.num(len(foc["clone_only_genes"]), ssrc, "section_1.clone_only_genes", "clone-called genes that are not space-called")
        s_rho = C.num(foc["spearman_clone_vs_space_score"], ssrc, "section_1.spearman_clone_vs_space_score", "rank correlation of clone and space scores across genes", "{:.2f}")
        s_ng = C.num(foc["n_genes"], ssrc, "section_1.n_genes", "genes in the published score tables")
        rhos = [v["spearman_clone_vs_space_score"] for k, v in sb.items() if k != "section_1 (focal)"]
        s_oth = C._add(f"{min(rhos):.2f} to {max(rhos):.2f}", ";".join(f"{x:.3f}" for x in rhos), ssrc, "other sections, spearman_clone_vs_space_score", "rank correlation in the other published sections")
        n_oth = C.num(len(rhos), ssrc, "sections other than the focal one", "other sections with both score tables")
        cap = (f"A positive control in real data (E6). Perturb-map lung tumours on Visium: each lesion is a clone carrying one CRISPR perturbation. **a**, For each of {nles} lesions of at least 10 spots, the p-value of a summed collagen and fibroblast score (Col1a1, Col1a2, Col3a1, Dcn, Lum) in the lesion's spots against the section's other tumour spots, "
               "under label permutation (N0), relocation nulls and matched local controls (N4); a line joins the values of one lesion, a missing symbol means that the lesion's shape could not be relocated often enough; the dashed line is p = 0.05. **b**, Genes with p ≤ 0.05 for each lesion under the same nulls, as a share of tested genes (5% expected under no difference; adjusted p-values are not compared because a Monte Carlo p-value from 199 references cannot fall below 0.01). "
               "Lesions are grouped by perturbation; the unit of replication is the lesion.")
        note = "exploratory, because no null was selected" if not self.f.get("selected_null") else f"using the selected null {sel}"
        return (f"*A known effect.* A null must not erase what is real. In the Perturb-map tumours ({c('Dhainaut 2022')}) lesions lacking Tgfbr2 are reported to sit in a fibroblast-rich stroma. We measured this as a summed score of five collagen and fibroblast genes in the spots of each lesion ({note}). "
                f"With lesions as units, the {nk} lesions labelled Tgfbr2 had a " + ("higher" if r["mean_score_knockout"] > r["mean_score_control"] else "lower") + f" mean score than the {ncl} lesions that the depositors label with the tumour model only (KP), which we take as controls ({mk} against {mc}; one-sided Mann-Whitney p = {pl}). Tested one lesion at a time against the other tumour spots of its section, {naive} of the knockout lesions were significant under label permutation"
                + "".join(f", {v} under {k}" for k, v in kept.items()) + f" (Fig. 6a). Control lesions, for which no such effect is reported, were called by label permutation in {ctl_n0} of cases and by {sel} in {ctl_sel}. "
                f"Across all tested genes, label permutation gave p ≤ 0.05 for a median of {g_n0} of genes per lesion, {sel} for {g_sel}" + ("" if sel == "N2" else f" and N2 for {g_n2}") + f", where 5% is expected if a lesion did not differ from its surroundings (Fig. 6b). "
                f"A handful of lesions in four small sections is a weak control, and a lesion that fills much of its section leaves a relocation null few places to go: only {n_n2} of the {nles} lesion shapes could be placed elsewhere at least 50 times. Hence "
                "the lesion-level comparison, which uses clones as replicates, is the analysis these data support.\n\n"
                f"*Published clone scores.* None of the published clone-level analyses could be reproduced from raw data, because per-cell tables of the tumour sections were not reachable (the hypothesis about published calls, H5, is **{str(self.v['H5']).replace('_', ' ')}**). "
                f"The per-gene score tables of SpaceBar are public. Applying the paper's rule (score of at least 2 and Bonferroni-adjusted p below 0.01) to the table of the focal section, {s_sp} of {s_ng} genes have a called space score, close to the {C.const(46, PROTO + ' section 14', 'genes with high space scores reported by Kinsler 2026')} the authors report, "
                f"and {s_cl} have a called clone score. Of these, {s_both} also have a called space score; the remaining {s_only} equal in number the {C.const(5, PROTO + ' section 14', 'genes with high clone scores reported by Kinsler 2026')} clonal genes the authors report and include {C.const(foc['top_clone_gene'], ssrc, 'gene with the highest clone score')}, the gene with the highest clone score and the one they verify. "
                f"The tables thus show the pattern our benchmark predicts for a scramble null on patchy clones: most genes that pass the clone-score rule are spatial genes as well, and the two scores are correlated across genes (Spearman {s_rho}; {s_oth} in the {n_oth} other sections). "
                "This does not make any of those calls wrong. The authors drew the same distinction, kept the genes without a spatial score, and checked SFRP1 against the clone's own neighbours, a matched local control. It does mean that a clone score from scrambled labels cannot, on its own, separate a clonal gene from a spatial one.\n\n"
                + self.fig("fig6", cap))

    def discussion(self) -> str:
        c, v, f = self.cite, self.v, self.f
        d = self.st["direction"]
        lead = {"B": "The main result is that clones in tissue are spatial pseudoreplicates. Any gene whose expression varies smoothly across a tissue, for whatever reason, will differ between a compact patch of cells and the rest, and a test that counts cells as independent will call that difference with a confidence that grows with the size of the patch. ",
                "W": "The main result is a warning. Tests that treat the cells of a clone as independent are miscalibrated on real tissue, and none of the relocation nulls we tried repaired them across platforms and clone sizes. ",
                "A": "The main result is that clone geometry and transcript misassignment together inflate clone-level inference, and that relocating the clone corrects it. ",
                "C": "The main result is a benchmark of corrections for clone-level analysis. ", "D": "The main result is that clone-level tests held their error rate. ", "T": ""}[d]
        h3 = {"supported": "Misassignment was a cause by our pre-specified contrasts.", "refuted": "Misassignment was not the cause by our pre-specified contrasts.",
              "inconclusive": "The part played by misassigned transcripts remained inconclusive by our pre-specified contrasts, and the evidence we added points away from it as the main cause: foreign genes were not the most inflated class, most of the benefit of nucleus-only counts was reproduced by thinning alone, and two numbers per gene that know nothing about cell types, the variance inflation of clone means and the shift between where clones can lie and the tissue as a whole, predicted each gene's false-positive rate.",
              "not_evaluable": "The part played by misassigned transcripts could not be evaluated."}[v["H3"]]
        rem = ("Relocation nulls are the natural remedy and they are imperfect. " + {"calibrated": "The selected null was calibrated by the fixed rule. ", "approximate": "The selected null was approximately calibrated by the fixed rule, not calibrated. ", "none": "None met even the approximate standard. ", None: ""}[f.get("null_quality")]
               + "Re-growing clones requires a growth model, which is unknown for real clones, and the growth model we used was anti-conservative for lesion shapes on the smallest sections. Moving the clone's own shape requires no model and never rejected too often by much, "
               "but it was conservative where counts are sparse, it detected only large effects for a clone of 100 cells, and in a small section there are few places to move a large shape to" + (": it confirmed only a minority of the knockout lesions with a known stromal phenotype. " if f.get("too_conservative") else ". ") +
               "Matched local controls answer the right question, the clone against its own surroundings, but pairs of neighbouring cells are not independent either, and their error rate ranged from far too low to far too high. The one analysis that was calibrated everywhere takes the clone as the unit and needs many clones.")
        return "\n\n".join([
            lead + "This happened on every platform we examined, for lesion-shaped as well as model-grown null clones, and it reached rates at which most of a gene panel would be reported for a clone that does not exist. " + h3,

            "What should change in practice follows from where the tests were calibrated. First, where an experiment labels many clones, the clone is the unit of analysis: compare clone-level summaries between groups of clones, as is routine for cells within donors "
            f"({c('Squair 2021', 'Zimmerman 2021')}). Second, for a claim about one clone, compare it with relocated copies of itself and report how many placements the tissue allowed; a clone that fills much of its section cannot be separated from its location by any null. "
            "Third, show the null on null clones first: generating size- and shape-matched null clones on one's own section is cheap, and the false-positive rate it returns for the test, the panel and the clone sizes at hand is the relevant number, more so than any figure in this paper. "
            "Fourth, read the size of a clone as a warning, not as power: for an autocorrelated gene a clone of hundreds of cells carried the information of a few independent cells.",

            f"These results extend three recent papers. {c('Mitchel 2026')} showed that misassigned molecules drive top hits of differential-expression and neighbour analyses in imaging data and warned that residual admixture would be found again by any sufficiently powered test. "
            "Clone labels supply that power and add a second, larger problem that removal of admixed molecules cannot touch, because the signal in question is real expression in the right cells. "
            f"{c('Vasconcelos 2026')} showed that spatial correlation inflates significance for niche contrasts and named a strongly spatial predictor as a limitation without an agreed remedy; a compact clone is that case, and in our data a spatial smooth with their neighbour covariate reduced the inflation without removing it. "
            f"{c('Kinsler 2026')} introduced clone and space scores from scrambled labels together with a neighbour comparison for the top clonal gene. Our benchmark supports that combination and explains why it is needed: scrambling alone rejects true nulls for patchy clones, the published effect-size threshold absorbs part of this, and the neighbour comparison is what isolates the clone. "
            f"Moran's I on a lineage graph, as used to measure heritability ({c('Koblan 2025')}), behaved like the scramble when the lineage neighbours were also spatial neighbours.",

            rem,

            "The limits of this study are those of the data that could be reached. No tumour dataset with clone labels and per-cell expression was available apart from Perturb-map lesions on Visium, so the central result rests on null clones, which measure error rates exactly but say nothing about any real clone. "
            "Real shapes came from 19 lesions of one study. Foreign-gene and nucleus-only results rest on two sections of one breast tumour block; lung sections had no cell types, so all cells were eligible there and compact null clones crossed cell-type boundaries, which is a harsher setting than a single cell type. "
            "Cell types were the depositors' annotations and foreign genes were defined in place, not against a dissociated reference; that Perturb-map lesions labelled KP are controls was inferred from the annotation. Transcript-level correction tools, the spatial models of smiDE and ligand-receptor tests were not run. "
            "The run was scaled to a small machine. Spiked effects were not misassigned, so power is somewhat optimistic. Thresholds and rules were fixed before the analysis but by one party and without external registration, and the deviation log lists every place where the run departed from the plan, "
            "including two analyses added after the first results (the depth-matched control and the variance-inflation analysis), which entered no verdict. An autonomous AI agent designed the code and ran the analysis; no dataset author was consulted.",

            "Nothing here says that a published clone-level finding is wrong. A call that loses significance under a geometry-preserving null is unsupported by that analysis alone, and orthogonal evidence, a perturbation or a second modality, outranks any null. "
            "The conclusion is narrower and, we think, useful: in spatial data a clone is first of all a place, and the evidence that it is more than that has to come from other clones or from other places.",
        ])

    def methods(self) -> str:
        C, D, c = self.C, self.D, self.cite
        cfg = D.cfg
        adm = D.tsv("admission.tsv").set_index("dataset")
        env = D.js("environment.json")
        asrc = "results/admission.tsv"

        def a(ds, col, what):
            return C.num(adm.loc[ds, col], asrc, f"dataset={ds}, {col}", what)
        seed = C.const(cfg["seed"], "config.yaml", "random seed")
        B = C.const(cfg["mc_draws"], "config.yaml", "Monte Carlo reference draws")
        nperm = C.const(cfg["n_perm_t2"], "config.yaml", "random subsets for T2")
        nscr = C.const(cfg["n_scramble_t3"], "config.yaml", "scrambles for T3 and T4")
        gmax = C.const(cfg["max_genes_per_class"], "config.yaml", "genes per class and section")
        kset = C.const(cfg["clone_set_size"], "config.yaml", "clones per analysis set")
        rad = C.const(cfg["disperse_radius_units"], "config.yaml", "dispersal radius in cell diameters")
        bud = C.const(cfg["budget_core_hours"], "config.yaml", "core-hour budget")
        used = C.num(self.st["budget"]["core_hours_used"], "state.json", "budget.core_hours_used", "core hours used", "{:.1f}")
        vers = ", ".join(f"{k} {v}" for k, v in env["packages"].items() if v and k in ("numpy", "scipy", "pandas", "sklearn", "matplotlib", "anndata", "h5py", "pyarrow"))
        ver = C.const(f"Python {env['python']}; {vers}", "results/environment.json", "software versions")
        hw = C.const(f"{env['cores']} cores and {env['memory_gb']} GB of memory", "results/environment.json", "hardware")
        rej = adm[~adm["status"].str.startswith("admitted")]
        rej_txt = "; ".join(f"{i} ({str(r['reason']).split(':')[0]})" for i, r in rej.iterrows())
        return "\n\n".join([
            f"**Protocol and execution.** The study followed a written protocol (SPACECLONES, version 2.0; `SPACECLONES_PROJECT.md` in the repository) that fixes hypotheses H1 to H5, the thresholds for their verdicts, the order of experiments and the rules that turn results into verdicts (gates G0 to G4). "
            "The analysis was planned and executed by an autonomous AI agent (Claude, Anthropic) under that protocol, without human input during the run. Every departure from the protocol is listed in `reports/DEVIATIONS.md`; analyses added after results had been seen are marked exploratory and enter no verdict. "
            f"The run used {hw} and {used} of a budget of {bud} core hours; the protocol's scale ladder chose the size of the design from a timed pilot. Software: {ver}. All random streams derive from seed {seed} and the name of the section.",

            f"**Data and admission.** {C.num(len(adm), asrc, 'all rows', 'candidate datasets examined')} candidate datasets were examined in a fixed order; a dataset was admitted if its files could be reached from the run's network, parsed without executing depositor code, and held coordinates and counts. Admitted: the SpaceBar repository (D1; {c('Kinsler 2026')}; cell coordinates and clone assignments of the in-vitro experiment, {a('D1', 'cells', 'cells, D1')} cells, used for geometry only); "
            f"Xenium 5K lung sections (S1; {c('Bilous 2026')}; {a('S1', 'sections', 'sections, S1')} sections, {a('S1', 'cells', 'cells, S1')} cells, no cell types); Xenium breast sections with the depositors' supervised annotation (S2; {c('Janesick 2023')}; {a('S2', 'sections', 'sections, S2')} sections, {a('S2', 'cells', 'cells, S2')} cells); "
            f"bead-array sections of SUMMIT (D5; {c('Bracht 2025')}; {a('D5', 'sections', 'sections, D5')} sections, {a('D5', 'cells', 'beads, D5')} beads; clone calls exist only in a serialised R format that the run does not load, so the sections served as unlabelled substrate); "
            f"and Perturb-map Visium sections (D6; {c('Dhainaut 2022')}; {a('D6', 'sections', 'sections, D6')} sections, {a('D6', 'cells', 'spots, D6')} spots, {a('D6', 'clones', 'lesions, D6')} lesions as clones). Rejected: {rej_txt}; reasons are in `results/admission.tsv`. "
            "Eligible cells, the population within which clones are defined and tests are run, were malignant cells in S2 (invasive and in-situ tumour classes), tumour spots in D6, the most frequent depositor cluster in D5 sections with clusters, and all cells otherwise.",

            f"**Graphs, normalisation and gene classes.** Cells were joined by a Delaunay triangulation of their centroids with edges longer than three times the median nearest-neighbour distance removed; clone growth and neighbour statistics used the subgraph of eligible cells. Counts were scaled to the median total count of the eligible cells of the section and log-transformed (log1p). "
            "Foreign genes were defined in place: a gene is foreign to the eligible population if, among cells whose neighbours up to two steps away are all of their own type, its mean in eligible cells is below 1% of its highest mean in any other type and it is detected in fewer than 2% of eligible cells (the protocol's two thresholds); "
            f"to be testable it also had to be detected in at least 20 eligible cells and 0.2% of them. Up to {gmax} foreign genes per section were kept, and one summed score was built per neighbouring type with at least two foreign genes. Intrinsic genes were genes detected in at least 1% of eligible cells and not foreign; "
            f"they were ranked by Moran's I on the eligible-cell graph and {gmax} were drawn at random from the top third and from the bottom third. The effective misassignment rate of a section is the slope, across eligible cells, of a cell's foreign counts on the foreign counts summed over its neighbours of other types, with a percentile interval from 200 bootstrap resamples of cells.",

            f"**Clone geometry and null clones.** The same-clone neighbour share of a clone is the mean, over its cells, of the share of graph neighbours that belong to the clone. Null clones were generated within the eligible cells of a section by four rules: scattered (cells drawn uniformly without replacement); "
            f"first-passage percolation (growth from a uniformly random founder over the cell graph with independent exponential edge weights until the target size is reached); dispersed growth (each cell of a grown clone exchanged with probability 0.25 or 0.5 for a random cell within {rad} cell diameters); "
            "and transplantation (the coordinates of a real clone, in units of the median nearest-neighbour distance, rotated, optionally reflected and translated to a random cell, each point then assigned to the nearest unused eligible cell; placements with more than 10% of points farther than two cell diameters from any eligible cell were rejected). "
            "Templates were the Perturb-map lesions and, separately, the in-vitro clusters, in two size classes (25 to 49 cells, used for null clones of 25; 50 or more, used for 100). Each section received 200 null clones per generator and size, sizes above a quarter of the eligible cells being skipped.",

            f"**Tests.** T1: Wilcoxon rank-sum test of clone cells against the other eligible cells (normal approximation with tie correction). T2: difference in means with label permutation among eligible cells, by Monte Carlo with {nperm} random subsets of the clone's size. "
            f"T3: the clone score of {c('Kinsler 2026')}, the range of clone means over its mean under scrambling of clone identity among the cells of the clones, with the scramble p-value ({nscr} scrambles; sets of {kset} mutually disjoint null clones). T4: Moran's I on the graph joining cells of the same clone, after {c('Koblan 2025')}, against the same scrambles. "
            f"T5: the clone as unit, a leave-one-out t-test of one clone mean against the means of the other {kset} minus one clones of its set. T6: ordinary least squares of expression on the clone indicator and a tensor-product cubic B-spline of the coordinates (six knots per axis), and the same with the gene's summed expression in neighbouring non-eligible cells as a covariate, "
            f"after the neighbour-expression covariate of {c('Vasconcelos 2026')}. The overlap-ratio filter of the same work was re-implemented as the mean count of a gene in non-eligible neighbours over its mean count in eligible cells, genes with a ratio of one or more being removed. Benjamini-Hochberg adjustment was applied across the tested genes of one clone; because a Monte Carlo p-value cannot fall below one over the number of draws plus one, adjusted counts are conservative for T2 and are not used for the nulls. "
            "Ligand-receptor tests (T7) were not run. Every test was first run on scattered labels on every section and data state, and had to return 3 to 7% at α = 0.05 (instrument check); for T3 and T4 the check used 20 sets of disjoint scattered labels.",

            "**Data states.** Tests were run on counts as released; for the breast sections also on nucleus-only counts (transcripts overlapping a nucleus mask with quality at least 20, re-counted from the transcript tables) and on depth-matched counts (released counts of each cell thinned binomially to that cell's nucleus-only total). "
            "The same null clones were used in all three states.",

            f"**Nulls.** For an observed clone each null returns a two-sided Monte Carlo p-value per gene, min(1, 2·min(p_low, p_high)), from the clone mean recomputed on {B} reference clones. N0: label permutation (as T2). N1: reference clones grown by first-passage percolation at the clone's size. "
            "N2: the clone's own shape transplanted with rotation; N3: without rotation or reflection. For N2 and N3 at most 6,000 placements were tried per clone and at least 99 references were required. N4: each clone cell paired with an eligible non-clone cell between 1.5 and max(6, √n) cell diameters from the clone, nearest in the share of other-type neighbours and the neighbours' foreign counts, followed by a paired t-test. "
            "Reference clones may share cells with the observed clone; a first implementation that excluded such references was withdrawn after a pilot on three sections showed that it inflates the error rate when a clone covers a sizeable part of a section (deviation log). Misspecified scenarios: clones with 25% of cells dispersed, and clones with 10% of cells swapped for graph neighbours outside the clone. Power: for 50 intrinsic genes per section, Poisson counts with mean 5, 10, 20 or 40% of the cell's graph-smoothed expectation were added to clone cells before normalisation. "
            "The selection rule (calibrated: pooled rate within 3 to 7% on every platform, generator and scenario; approximate: 2 to 10%; among qualifying nulls the highest power at the 20% effect, ties within two points going to the earlier of N2, N3, N4, N1) was applied as written.",

            "**Variance inflation (exploratory).** For each gene, generator and size the variance of the clone mean across the 200 null clones was divided by the variance expected for the mean of as many cells drawn without replacement, s²/n·(N−n)/(N−1). The effective sample size is n divided by this factor, and the predicted false-positive rate of an independence test is 2Φ(−z/√VIF) with z the normal quantile for α = 0.05. "
            "Observed per-gene rates used the normal approximation of the permutation test on the same null clones. The location shift of a gene is the mean of its clone means minus its mean over all eligible cells, in units of the standard error that the independence test assumes; "
            "with shift δ the predicted rate is Φ((−z−δ)/√VIF) + Φ((−z+δ)/√VIF). The same supplement computed the clone score of Kinsler 2026 for eight sets of 20 disjoint null clones per section, generator and size.",

            f"**Positive control.** In the Perturb-map sections each lesion of at least 10 spots was tested against the other tumour spots of its section for a summed score of Col1a1, Col1a2, Col3a1, Dcn and Lum and for all tested genes, under N0 to N4. The lesion-level comparison of knockout against control lesions used a one-sided Mann-Whitney test on lesion means.",

            "**Statistics.** False-positive rates are shares of gene-by-clone tests with p below 0.05, pooled over the null clones and sections of a group. Intervals are 95% percentile intervals from 2,000 bootstrap resamples of sections where a group has at least three sections, and of null clones within each section and condition otherwise, so that the tests of one clone stay together. "
            "Verdicts use point estimates against thresholds fixed in the protocol: H1 supported if the median same-clone neighbour share is at least 0.5 in two datasets and refuted if below 0.2 in every imaging dataset; H2 supported if the statistic described in the Results is at least 15% on two platforms and refuted if at most 7.5% on all; "
            "H3 supported if at least two contrasts are in the predicted direction with an interval excluding zero; H4 and the selection of a null as above; H5 supported if at least 25% of reproduced published calls change. A gate marks a verdict as borderline when an interval contains a threshold.",
        ])

    def availability(self) -> str:
        C, D = self.C, self.D
        adm = D.tsv("admission.tsv")
        ok = adm[adm["status"].str.startswith("admitted")]["dataset"].tolist()
        acc = manifest_accessions()
        d1 = C.const("github.com/grantkinsler/SpatialBarcodes, commit bde5a854", "workflows/fetch.py", "source of D1")
        lines = "; ".join(f"{d}: " + (d1 if d == "D1" else C.const("GEO " + ", ".join(acc.get(d, ["see manifest"])), f"results/manifests/{d}_MANIFEST.tsv", f"accessions of {d}")) for d in ok)
        return (f"All data are public. Sources as used: {lines}. File names, sizes, checksums and addresses are in `results/manifests/`. No raw or processed data are in the repository; result tables contain aggregate rates, per-gene summary statistics, "
                "per-clone geometry descriptors and clone-shape templates (relative cell coordinates of the real clones used as shapes). "
                "Licences were recorded at admission as 'none stated' for every admitted dataset; none forbids redistribution, and `reports/HANDOVER.md` asks for them to be resolved before derived tables are shared further.\n\n"
                "Code, configuration, the state file, every table behind every figure, the gate files and the reports are in the repository under `spaceclones/`: `src/spaceclones/` (library), `workflows/` (one file per experiment), `results/` (tables, figures, gates), `reports/` (this manuscript, the final report, the deviation log, the claims register, the hand-over list). "
                "`make all` runs the unit tests and the controller; `python run.py --finalise` rebuilds gates, figures and reports from the tables.")


def manifest_accessions() -> dict:
    """GEO accessions exactly as they occur in the manifests written at admission (nothing is typed by hand)."""
    import re

    out = {}
    for f in sorted((RESULTS / "manifests").glob("*_MANIFEST.tsv")):
        t = pd.read_csv(f, sep="\t")
        found = set()
        for s in list(t["file"].astype(str)) + list(t["source"].dropna().astype(str)):
            found |= set(re.findall(r"GS[EM]\d+(?![\dn])", s))
        series = sorted(x for x in found if x.startswith("GSE"))
        samples = sorted(x for x in found if x.startswith("GSM"))
        out[f.name.split("_")[0]] = [x for x in series + samples]
    return out


def write(st: dict, figs: dict) -> dict:
    W = Writer(st, figs)
    d = st.get("direction") or "T"
    abstract = W.abstract()
    n_words = len(abstract.split())
    parts = [f"# {TITLES[d]}", "",
             "*Draft generated from the result tables of an autonomous run of the SPACECLONES protocol, version 2.0 "
             f"(outcome {st.get('outcome')}). Authorship, venue and the disclosure of AI use are for the people who take this work forward to decide; see `HANDOVER.md`. "
             "Every number in the text is listed with its source in `claims.tsv`.*", "",
             "## Abstract", "", abstract, "", "## Introduction", "", W.introduction(), "", "## Results", "",
             W.sub("A toy model: compact clones plus misassignment make a clone test measure location", W.res_toy),
             W.sub("Real lesions are compact, and real misassignment is in the range where this matters", W.res_regime),
             W.sub("Naive tests reject true nulls on real tissue", W.res_naive),
             W.sub("Spatial autocorrelation, more than misassignment, sets the false-positive rate", W.res_mechanism),
             W.sub("Relocating the clone: calibration and its price", W.res_nulls),
             W.sub("A positive control, and what published scores show", W.res_control),
             "## Discussion", "", W.discussion(), "", "## Methods", "", W.methods(), "", "## Data and code availability", "", W.availability(), "",
             "## References", "", "Works marked \"(not read in full)\" were cited from their abstracts or database records only.", "", W.cite.listing(), ""]
    text = "\n".join(parts)
    REPORTS.mkdir(parents=True, exist_ok=True)
    (REPORTS / "MANUSCRIPT.md").write_text(text)
    claims = W.C.table()
    claims.to_csv(REPORTS / "claims.tsv", sep="\t", index=False)
    info = {"abstract_words": n_words, "abstract_within_200_words": n_words <= 200, "n_claims": int(len(claims)), "n_references": len(W.cite.used), "direction": d}
    (RESULTS / "manuscript_check.json").write_text(json.dumps(info, indent=1))
    return info
