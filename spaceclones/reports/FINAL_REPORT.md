# SPACECLONES: final report

Protocol version 2.0. Started 2026-12-15T21:07:33+00:00; report written 2026-12-15T23:16:51+00:00.

## 1. Outcome

Outcome code **COMPLETE_B**. Direction **B**: spatial pseudoreplication of clones. The single most important number is the H2 statistic of gate G2: with real lesion shapes placed at random on real tissue, where no clonal effect exists, the label-permutation test at a nominal 5% rejected: Visium 32.8% (95% interval 25.0% to 41.5%; 3 sections; foreign score); Xenium 23.8% (95% interval 20.8% to 26.9%; 2 sections; foreign score); bead array 9.8% (95% interval 7.8% to 11.6%; 2 sections; foreign score).

## 2. What ran

| step | status | core hours | attempts | note |
|---|---|---|---|---|
| E0 | done | 0.0736 | 1 | exact match with Appendix A (reference script and port) |
| DATA | done | 0.113 | 1 | 5 datasets admitted, 7 rejected; see results/admission.tsv |
| E1 | done | 0.0013 | 1 | {"n_clones_ge10": 664, "n_clones_ge25": 117, "n_templates": 117} |
| E2 | done | 0.017 | 1 | 15 sections |
| E3 | done | 2.1 | 2 | {"level": "L3", "tasks": 19, "arms": ["as_released", "nucleus_only", "depth_matched"], "failed": [], "runs": 2, "second_run_identical_rates": true} |
| E4 | done | 1.06 | 1 | {"n_done": 15, "n_planned": 15, "failed": []} |
| E5 | skipped | 0 | 1 | no study had an admitted dataset with clone labels and per-cell expression |
| E6 | done | 0.0098 | 1 | {"n_lesions": 20, "n_tgfbr2": 4, "n_control": 13} |
| E7 | skipped | 0 | 0 | conditions of gate G4 not met: null calibrated; not too conservative; two of D3, D4, D5 with clone labels |

Budget used: 3.37 core hours (summed over worker processes; E3 ran twice with identical seeds, see DEVIATIONS.md). Elapsed time was not tracked separately; with two worker processes it is roughly half of the core time for E3 and E4.

Hardware: 2 cores, 7.8 GB memory, GPU none, R not installed. Python 3.13.18; numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, sklearn 1.9.1, matplotlib 3.11.2, anndata 0.14.0, h5py 3.16.0, pyarrow 26.0.1, yaml 6.0.3, pytest 9.1.1.

E3 scale level: **L3** (projected core hours per level: L3 0.79, L2 0.26, L1 0.05; share available 2.80). Sections: 15; arms: as_released, depth_matched, nucleus_only.

## 3. Data

| dataset | status | flags | sections | cells | clones | eligible | licence | reason |
|---|---|---|---|---|---|---|---|---|
| D1 | admitted_with_flags | geometry_only;in_vitro;no_expression;count_mismatch | 3 | 45951 | 8270 | all cells | none stated | the public repository holds per-cell coordinates and clone assignments for the in-vitro experiment only; the in-vivo sections are present as per-gene score tables, raw data being available on request |
| D2 | rejected |  |  |  |  |  |  | unreachable: processed MERFISH and lineage data are on figshare.com, which this environment's network policy does not allow |
| S1 | admitted_with_flags | no_celltypes;subset_of_sections | 4 | 416959 | 0 | all cells | none stated (GEO) | first four of 41 samples in sorted order (budget); no cell-type annotation in the deposit and no reference fetched |
| S5 | rejected |  |  |  |  |  |  | unreachable: processed files are on pklab.org and original sources on hosts that this environment's network policy does not allow |
| D4 | rejected |  |  |  |  |  |  | unreachable: the archive is on zenodo.org, which this environment's network policy does not allow |
| D3 | rejected |  | 0 |  |  |  |  | missing_coordinates |
| D5 | admitted_with_flags | celltype_is_depositor_cluster;no_celltypes;no_clone_labels | 5 | 159322 | 0 | most frequent depositor cluster, or all beads | none stated (GEO) | clone calls exist only as .rds files (a format that can run code): not loaded, so the dataset serves as a bead-array substrate; first five .h5ad sections in sorted order |
| S2 | admitted |  | 2 | 286532 | 0 | malignant: Invasive_Tumor+Prolif_Invasive_Tumor+DCIS_1+DCIS_2 | none stated (GEO) |  |
| S3 | rejected |  |  |  |  |  |  | budget: not attempted (tissue-microarray cores; the DATA share was spent on the datasets earlier in the order that could be reached) |
| D6 | admitted | clone_labels_are_lesions | 4 | 6363 | 20 | tumour spots (depositor k-means annotation) | none stated (GEO) |  |
| S4 | rejected |  |  |  |  |  |  | budget: not attempted |
| D7 | rejected |  |  |  |  |  |  | unreachable: data location UNVERIFIED and the article page is on a host that this environment's network policy does not allow |

## 4. Gates

**G0. What do the admitted data allow?** Substrates: S1, D5, S2, D6. Clone-labelled: D1, D6 (with expression: D6). Route **FULL**: run all experiments.

**G1. Are real clones compact (H1)?** Fixed thresholds: supported: median same_clone_frac >= 0.5 for clones of >= 25 cells in at least two datasets; refuted: median < 0.2 in every imaging dataset. Median same-clone neighbour share, clones of 25 or more cells: {'D1': 0.157, 'D6': 0.603} (clones: {'D1': 98, 'D6': 19}). Verdict H1 **refuted** (borderline: a median lies within 0.05 of a threshold). Branch: E3 runs; the generator feeding H2 is transplant where shape templates exist, fpp otherwise.

**G2. Are naive tests miscalibrated on real tissue (H2), why (H3), and do corrections suffice?** Fixed thresholds: H2 supported: >= 15% on at least two platforms; H2 refuted: <= 7.5% on every platform, at least two evaluated; H3: at least two contrasts in the predicted direction (difference > 0 with a 95% interval excluding 0); corrections_sufficient: on every platform with H2 statistic >= 15%, a correction arm brings it to <= 7.5%. Visium: 32.8% (25.0% to 41.5%), 3 sections, generator transplant_D6, class foreign_score. Xenium: 23.8% (20.8% to 26.9%), 2 sections, generator transplant_D6, class foreign_score. bead array: 9.8% (7.8% to 11.6%), 2 sections, generator transplant_D6, class foreign_score. Contrast 'foreign genes minus intrinsic genes (as released)': difference -13.2 points (-18.3 to -7.4), not in the predicted direction. Contrast 'foreign genes and scores: as released minus nucleus-only': difference +4.1 points (+3.3 to +4.9), in the predicted direction. Contrast 'Slide-seq minus Slide-tags on the same tumours': not computed (dataset D4 unreachable). Correction arm orm_filter (T2) on Visium: 7.1% (class foreign). Correction arm orm_filter+covariate (T6cov) on Visium: 6.8% (class foreign). Correction arm nucleus_only (T2) on Xenium: 12.1% (class foreign_score). Correction arm orm_filter (T2) on Xenium: 56.7% (class intrinsic_high). Correction arm orm_filter+covariate (T6cov) on Xenium: 21.0% (class intrinsic_high). Verdicts: H2 **supported**, H3 **inconclusive**, corrections_sufficient **False**. Branch: E4 in full.

**G3. Is there a calibrated null (H4)?** Fixed thresholds: calibrated: pooled false-positive rate within 3-7% on every platform and scenario; approximate: within 2-10%. Quality by null: {'N0': 'none', 'N1': 'approximate', 'N2': 'approximate', 'N3': 'approximate', 'N4': 'none'}; range of pooled false-positive rates: {'N0': [6.0, 25.5], 'N1': [2.8, 8.7], 'N2': [2.7, 6.5], 'N3': [2.7, 5.4], 'N4': [2.0, 21.0]} (percent). Power at the 20% spike-in, 100-cell clones: {'N0': 32.4, 'N1': 20.7, 'N2': 19.4, 'N3': 21.8, 'N4': 17.0} (percent). Selected null **N3**, quality **approximate**, H4 **inconclusive**. Branch: E5 and E6 use the selected null.

**G4. Do published calls change (H5), and does the null keep real effects?** Fixed thresholds: H5 supported: >= 25% of calls change in a study with fidelity ok; H5 refuted: < 10% in every such study; too_conservative: selected null detects the 20% spike-in in fewer than half as many cases as N0, or retains fewer than half of known effects in every evaluable positive control. Per study: no study with a passed fidelity check. Positive-control retention: {'D6 Tgfbr2 knockout lesions, stromal score': 0.25}. Power ratio: {'selected': 'N3', 'power20_selected': 0.2182616033755274, 'power20_N0': 0.32431666666666664}. H5 **not_evaluable**; too_conservative **True**. E7 conditions: None.

## 5. Results

### E0. Toy simulation

The reference script and the package port both reproduce Appendix A exactly (largest absolute difference 0.0 and 0.0 percentage points). Median same-clone neighbour share of toy clones: {'blobs': {'25': 0.72, '100': 0.8593957228116711, '400': 0.9348527289703761}, 'regional': {'25': 0.7656947727869714, '100': 0.8672326546274313, '400': 0.927982912573273}}.

![Figure 1. Toy simulation (E0).](../results/E0/figures/fig1.png)

Figure 1. Toy simulation (E0).

### E1. Clone geometry census

| dataset | n_clones | median_size | median_same_clone_frac | q25 | q75 | median_components | median_gyration_ratio | imaging | median_same_clone_frac_high_conf |
|---|---|---|---|---|---|---|---|---|---|
| D1 | 98 | 34.5 | 0.157 | 0.128 | 0.188 | 22 | 33.6 | True | 0.168 |
| D6 | 19 | 64 | 0.603 | 0.559 | 0.75 | 7 | 3.5 | False | 0.603 |

Templates:

| dataset | size_class | n_templates |
|---|---|---|
| D1 | 25 | 85 |
| D1 | 100 | 13 |
| D6 | 25 | 6 |
| D6 | 100 | 13 |

![Figure 2. Clone geometry (E1) and misassignment (E2).](../results/E1/figures/fig2.png)

Figure 2. Clone geometry (E1) and misassignment (E2).

### E2. Misassignment per section

| dataset | section | platform | n_eligible | n_genes | n_foreign_tested | n_scores | foreign_share_of_counts | dose_response_slope | effective_rho | effective_rho_lo | effective_rho_hi |
|---|---|---|---|---|---|---|---|---|---|---|---|
| S2 | Xenium_breast_Rep1 | Xenium | 62755 | 313 | 19 | 2 | 0.00203 | 0.0088 | 0.0565 | 0.0527 | 0.06 |
| S2 | Xenium_breast_Rep2 | Xenium | 34805 | 313 | 18 | 2 | 0.00223 | 0.00954 | 0.0586 | 0.0517 | 0.067 |
| S1 | GSM9509134_NSCLC_5k_L1_L1 | Xenium | 67763 | 5001 | 0 | 0 |  |  |  |  |  |
| S1 | GSM9509135_NSCLC_5k_L3_L3 | Xenium | 219387 | 5001 | 0 | 0 |  |  |  |  |  |
| S1 | GSM9509136_NSCLC_5k_L5_L5 | Xenium | 64937 | 5001 | 0 | 0 |  |  |  |  |  |
| S1 | GSM9509137_NSCLC_5k_L6_L6 | Xenium | 64872 | 5001 | 0 | 0 |  |  |  |  |  |
| D5 | GSM9269159_Mouse_xenograft_spatial | bead array | 10284 | 41480 | 0 | 0 |  |  |  |  |  |
| D5 | GSM9269160_BE_section1 | bead array | 32875 | 24446 | 0 | 0 |  |  |  |  |  |
| D5 | GSM9269161_BE_section2 | bead array | 15948 | 18789 | 100 | 3 | 0.0447 | -0.00148 | 0.0912 | 0.0796 | 0.104 |
| D5 | GSM9269164_CRC_spatial | bead array | 20164 | 24972 | 0 | 0 |  |  |  |  |  |
| D5 | GSM9539170_Proximal_stomach | bead array | 6059 | 15893 | 100 | 1 | 0.00873 | 0.00221 | 0.292 | 0.246 | 0.337 |
| D6 | KP_1 | Visium | 540 | 32289 | 10 | 1 | 2.15e-05 | 4.63e-05 | 0.118 | 0.0617 | 0.184 |
| D6 | KP_2 | Visium | 639 | 32289 | 17 | 1 | 3.42e-05 | 7.12e-05 | 0.151 | 0.108 | 0.205 |
| D6 | KP_3 | Visium | 713 | 32289 | 7 | 1 | 1.82e-05 | 0.000184 | 0.15 | 0.082 | 0.253 |
| D6 | KP_4 | Visium | 724 | 32289 | 0 | 0 |  |  |  |  |  |

### E3. Null clones on real tissue

False-positive rate (%) at a nominal 5%, all genes, null clones of 100 cells, data as released, pooled over sections:

| test | platform | fpp | scattered | transplant_D6 |
|---|---|---|---|---|
| T1 | Visium | 26.3 | 5.0 | 19.5 |
| T1 | Xenium | 21.6 | 4.4 | 19.2 |
| T1 | bead array | 16.9 | 4.5 | 16.2 |
| T2 | Visium | 25.7 | 4.9 | 19.2 |
| T2 | Xenium | 17.6 | 5.0 | 15.7 |
| T2 | bead array | 6.9 | 5.0 | 6.3 |
| T3 | Xenium | 42.6 | 4.6 | 31.8 |
| T3 | bead array | 15.8 |  | 11.0 |
| T4 | Xenium | 49.8 | 4.6 | 40.8 |
| T4 | bead array | 23.0 |  | 18.4 |
| T5 | Visium | 3.4 | 5.0 | 5.1 |
| T5 | Xenium | 5.2 | 5.0 | 5.4 |
| T5 | bead array | 5.5 | 5.9 | 5.8 |
| T6 | Visium | 8.6 | 4.9 | 8.5 |
| T6 | Xenium | 11.4 | 4.6 | 9.3 |
| T6 | bead array | 6.5 | 5.2 | 5.7 |
| T6cov | Visium | 8.1 | 4.9 | 7.9 |
| T6cov | Xenium | 15.3 | 4.8 | 12.1 |
| T6cov | bead array | 6.3 | 5.0 | 5.5 |

Instrument check: 124 of 124 test-by-section checks within 3-7%.

![Figure 3. Naive tests on real tissue (E3).](../results/E3/figures/fig3.png)

Figure 3. Naive tests on real tissue (E3).

![Figure 4. Mechanism (E3).](../results/E3/figures/fig4.png)

Figure 4. Mechanism (E3).

![Extended data figure 1. Instrument check.](../results/E3/figures/figS1.png)

Extended data figure 1. Instrument check.

### E4. Nulls

Pooled false-positive rate (%) at a nominal 5%, all genes:

| null | scenario | generator | Visium | Xenium | bead array |
|---|---|---|---|---|---|
| N0 | matched | fpp | 21.5 | 18.8 | 7.5 |
| N0 | matched | transplant_D6 | 17.9 | 13.5 | 6.0 |
| N0 | misspec_dispersed | fpp_d25 | 22.0 | 17.1 | 6.5 |
| N0 | misspec_label_noise | fpp | 25.5 | 17.8 | 6.7 |
| N1 | matched | fpp | 5.0 | 3.8 | 4.6 |
| N1 | matched | transplant_D6 | 8.7 | 2.8 | 3.3 |
| N1 | misspec_dispersed | fpp_d25 | 8.5 | 3.4 | 3.4 |
| N1 | misspec_label_noise | fpp | 5.0 | 3.8 | 3.0 |
| N2 | matched | fpp | 5.9 | 4.4 | 3.0 |
| N2 | matched | transplant_D6 | 5.2 | 3.4 | 2.7 |
| N2 | misspec_dispersed | fpp_d25 | 6.5 | 4.0 | 2.9 |
| N2 | misspec_label_noise | fpp | 6.5 | 4.0 | 2.9 |
| N3 | matched | fpp | 5.0 | 4.4 | 3.0 |
| N3 | matched | transplant_D6 | 4.6 | 3.4 | 2.7 |
| N3 | misspec_dispersed | fpp_d25 | 4.6 | 3.9 | 2.9 |
| N3 | misspec_label_noise | fpp | 5.4 | 3.9 | 2.8 |
| N4 | matched | fpp | 16.7 | 7.1 | 3.5 |
| N4 | matched | transplant_D6 | 12.3 | 4.0 | 2.1 |
| N4 | misspec_dispersed | fpp_d25 | 19.7 | 6.2 | 3.2 |
| N4 | misspec_label_noise | fpp | 21.0 | 6.4 | 2.9 |

Selected: N3 (approximate). Power at the 20% spike-in: N0 32.4%, N1 20.7%, N2 19.4%, N3 21.8%, N4 17.0%.

![Figure 5. Nulls (E4).](../results/E4/figures/fig5.png)

Figure 5. Nulls (E4).

### E5. Re-analysis of published clone-level analyses

| study | dataset | admitted_with_clone_labels_and_expression | fidelity | reason |
|---|---|---|---|---|
| SpaceBar | D1 | False | not_run | the public repository holds per-cell coordinates and clone assignments for the in-vitro experiment only; the in-vivo sections are present as per-gene score tables, raw data being available on request |
| PEtracer | D2 | False | not_run | unreachable: processed MERFISH and lineage data are on figshare.com, which this environment's network policy does not allow |
| SPACE-seq | D3 | False | not_run | missing_coordinates |
| KP-Tracer | D4 | False | not_run | unreachable: the archive is on zenodo.org, which this environment's network policy does not allow |

No study could be re-analysed. The only clone-level results that could be read are SpaceBar's published per-gene score tables (called = score of at least 2 and Bonferroni-adjusted p below 0.01, the paper's rule):

| section | n_genes | n_clone_called | n_space_called | n_clone_called_also_space_called | spearman_clone_vs_space_score | spearman_p | top_clone_gene | top_space_gene |
|---|---|---|---|---|---|---|---|---|
| section_1 (focal) | 119 | 25 | 48 | 20 | 0.617 | 7.58e-14 | SFRP1 | VEGFA |
| roi_1 | 115 | 33 | 15 | 7 | 0.546 | 2.71e-10 | BGN | NFATC2 |
| run2_roi_2 | 114 | 17 | 1 | 0 | 0.551 | 2.05e-10 | FN1 | COL5A2 |
| run2_roi_3 | 114 | 18 | 11 | 2 | 0.249 | 0.00751 | SLIT2 | COL9A3 |

### E6. Positive controls

| control | evaluable | n_knockout_lesions | n_control_lesions | mean_score_knockout | mean_score_control | lesion_level_p_one_sided | naive_significant_share | selected_null | retained_share | retained_share_N1 | retained_share_N2 | retained_share_N3 | retained_share_N4 | reason |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D6 Tgfbr2 knockout lesions, stromal score | True | 4 | 13 | 4.43 | 3.1 | 0.00042 | 1 | N3 | 0.25 | 0.25 | 0.25 | 0.25 | 0.75 |  |
| D5 xenograft, two cell lines | False |  |  |  |  |  |  | N3 |  |  |  |  |  | per-bead cell-line labels exist only in .rds files, which are not loaded |

![Figure 6. Positive control in real data (E6).](../results/E6/figures/fig6.png)

Figure 6. Positive control in real data (E6).

### E7. Applications

Not run: the conditions of gate G4 were not met (see the gate).

### EL. Literature check

Status: done. Pre-empted: False. Judged from titles and abstracts only; no full text was read for this step. Nearest records, for a person to check: Yang 2026 (bioRxiv); Darvish Shafighi 2026 (Bioinformatics); Xue 2026 (bioRxiv); Lin 2026 (bioRxiv); Li 2026 (bioRxiv).

## 6. Hypotheses

| hypothesis | statement | verdict | gate | borderline |
|---|---|---|---|---|
| H1 | Real clones are spatially compact (median same-clone neighbour share at least 0.5 for clones of 25 or more cells, in two datasets). | refuted | G1 | yes |
| H2 | Naive clone-level tests are miscalibrated for compact null clones on real tissue (false-positive rate at least 15% at a nominal 5%, on two platforms). | supported | G2 | no |
| H3 | Transcript misassignment is a cause of the miscalibration (at least two contrasts in the predicted direction). | inconclusive | G2 | no |
| H4 | A geometry-preserving null restores calibration (3-7% on every platform and under every misspecification) and keeps power. | inconclusive | G3 | no |
| H5 | A substantial share of published clone-level calls changes under the calibrated null (at least 25% in one study with a passed fidelity check). | not_evaluable | G4 | no |

Evidence for each verdict is in the gate paragraphs above and in `results/gates/`.

## 7. Deviations

Every departure from SPACECLONES_PROJECT.md (version 2.0), with its reason.

- 2026-12-15T21:07:27+00:00 — config.yaml was written with budgets matched to this environment (2 CPU cores, 7.8 GB RAM, 60 GB free disk, one working session) instead of the protocol defaults (6000 core-hours, 240 wall-hours, 800 GB): budget 8 core-hours and 4 wall-hours, max_disk_gb 45, no GPU, no R. The E3 scale ladder and the admission size rule absorb the difference.
- 2026-12-15T21:07:27+00:00 — Parameters the protocol leaves open were fixed in config.yaml before any real-data result: 100 genes per gene class and section, 1000 Monte Carlo subsets for T2, 1000 scrambles for T3/T4 on null clones, dispersal radius of 10 median nearest-neighbour distances, template size classes (25-49 cells -> 25; 50 or more -> 100), 20 clones per analysis set for T3/T4/T5.
- 2026-12-15T21:07:27+00:00 — Null-model reference clones (N1-N3) are required to share no cell with the observed clone, so that a true effect in the observed clone cannot leak into its own reference distribution. The protocol does not state this; it was fixed before any real-data result after a unit test on synthetic data showed the power loss.
- 2026-12-15T21:07:27+00:00 — N4 (matched local controls): the outer limit of the distance band is max(6, sqrt(clone size)) median nearest-neighbour distances instead of a fixed band, so that the ring holds enough control cells for large clones. Fixed before any real-data result.
- 2026-12-15T21:07:27+00:00 — gyration_ratio uses the local area per cell estimated from the distance to the 6th nearest neighbour; T5 (clone as unit) is implemented as a leave-one-out t-test of one clone mean against the other clones of a set of 20; T6 uses tensor-product cubic B-splines (6 knots per axis). These are implementation choices within the protocol's definitions.
- 2026-12-15T21:15:29+00:00 — Shape templates are used by source dataset. Lesion shapes from D6 (compact tumour lesions) are the primary real-shape templates (generator transplant_D6, which feeds the H2 statistic). Clusters of 25 or more cells from the D1 in-vitro experiment are kept as a separate generator (transplant_D1): cells in that experiment divided at most twice before fixation, so clusters of that size are more likely shared barcode combinations than clones, and their dispersed geometry (median same-clone neighbour fraction 0.16, median 22 connected components) should not be read as the shape of a clone in tissue. Decided after E1 and before any E3 result.
- 2026-12-15T21:15:29+00:00 — Gate G1 returned 'refuted' by its fixed rule (the only imaging dataset with clone labels, D1 in vitro, has a median same-clone neighbour fraction of 0.16 for clusters of 25 or more cells), flagged borderline. The caveat of the previous entry applies: the verdict says little about clones in tissue. Tumour lesions in D6 are compact (median 0.60).
- 2026-12-15T21:15:29+00:00 — Foreign genes are defined against an in-situ interior reference in every dataset (flag reference_in_situ): the matched dissociated references were not fetched within the DATA budget share. A usable foreign gene must also be detected in at least max(20, 0.2%) of eligible cells so that it can be tested.
- 2026-12-15T21:15:29+00:00 — smiDE and cellAdmix could not be installed (no R in this environment). The overlap-ratio filter and the neighbour-expression covariate of Vasconcelos 2026 were re-implemented (data states orm_filter and orm_filter+covariate, test T6cov); cellAdmix, resolVI, SPLIT and MisTIC arms are skipped. T7 (ligand-receptor tools) is skipped: liana and squidpy were not installed.
- 2026-12-15T22:12:08+00:00 — E3 additions that enter no gate: (a) a depth-matched data state for the two breast sections (released whole-cell counts thinned, cell by cell, to that cell's nucleus-only depth), because nucleus-only counts are also shallower and lower depth alone lowers false-positive rates; (b) a supplement (workflows/e3b.py) with the variance inflation of clone means per gene and the clone score of Kinsler 2026 for sets of null clones. Both were designed after the first E3 tables had been seen and are reported as exploratory.
- 2026-12-15T22:12:08+00:00 — Instrument check of T3 and T4: independent scattered clones are almost never mutually disjoint, so the first check built only one to three sets per section and its sampling error exceeded the 3-7% window (two checks fell outside it). Under the repair rule the check now draws 20 sets of disjoint scattered labels directly, on its own random stream; all checks then pass. The tests themselves were not changed.
- 2026-12-15T22:12:08+00:00 — E3 was run twice with identical seeds. The second run stores, for every condition, the number of rejected tests per null clone, which the protocol's interval for fewer than three sections needs (bootstrap over null clones). Rates are identical between the runs; the comparison is in results/E3/tables/rerun_check.json.
- 2026-12-15T22:12:08+00:00 — WITHDRAWN: the rule that reference clones of N1-N3 share no cell with the observed clone (third entry above). The pilot of E4 (20 null clones per condition on three sections; no recorded result) showed that the rule makes the Monte Carlo test anti-conservative when a clone is a sizeable part of the section: on a Visium section with 639 tumour spots, N1 tested against clones of its own generator rejected 64% of true nulls at 100 spots. References are now drawn exactly as the protocol defines N1 and N2, overlap allowed; a unit test covers the case. The pilot's numbers are not used anywhere.
- 2026-12-15T22:12:08+00:00 — N2 and N3 try at most 6,000 placements per observed clone and are evaluated when at least 99 of the 199 reference clones were obtained; otherwise the clone has no p-value for that null (counted in n_clones_tested). Without the cap a shape that rarely fits elsewhere in a small section took minutes per clone.
- 2026-12-15T22:12:08+00:00 — E4 uses 80 of the 200 null clones of each condition as observed clones (budget), the conditions fpp at 25, 100 and 400 cells and lesion shapes at 25 and 100 cells, and two misspecifications: (a) 25% dispersed clones and (c) 10% label noise. Misspecification (b), lesion-shaped clones tested with N1, is the lesion-shape rows of the N1 column. Misspecification (d), a changed eligible mask, and null N5 were not run. The model-based comparator of step 4 is T6 in E3.
- 2026-12-15T22:12:08+00:00 — Intervals: for a pooled rate over fewer than three sections the protocol asks for a bootstrap over null clones; this is implemented as a bootstrap of null clones within each section-by-condition cell, keeping all tests of one clone together. Tables written before per-clone counts existed fall back to a Wilson interval and say so.
- 2026-12-15T22:12:08+00:00 — Module names differ from the protocol's layout: stats.py holds the tests (protocol: tests.py), prep.py the foreign-gene sets and gene classes (spill.py), state.py and controller.py the budget and controller (budget.py), workflows/data.py the admission (admission.py), and the experiments are single files workflows/e0.py ... e6.py. Field-shift (N3 of the protocol) is implemented for one clone at a time as a rigid shift of its own shape without rotation.
- 2026-12-15T22:12:08+00:00 — The steps were launched one at a time by the agent, through the same workflow functions that run.py calls, because the session's compute tool limits the running time of one call; run.py was then run in resume mode for the gates and FINALISE. Downloads went through the session's GEO client and git, not through workflows/fetch.py.
- 2026-12-15T22:12:08+00:00 — EL (literature check) was run by the agent with the session's literature tools between G2 and G4; the three protocol queries were sent to Consensus verbatim and, shortened, to PubMed (which requires every term to match). Results were judged from titles and abstracts only.

## 8. Limitations

- Thresholds and design were fixed in advance, but by one party and not registered externally.
- The toy's parameters were chosen, not measured.
- Spiked effects are not themselves misassigned, so power is optimistic.
- One clone in one section cannot be separated from its location by any null.
- No clone-labelled dataset with per-cell expression in tumours could be reached except the Perturb-map lesions (D6); null clones on unlabelled tissue carry the main result.
- Real clone shapes come from 19 lesions of one study (D6) and from in-vitro barcode clusters (D1) whose larger clusters are probably barcode collisions; real barcoded clones in tissue may be more or less compact.
- Cell types are the depositors' annotations (S2, D5, D6); foreign genes were defined from an in-situ interior reference, not from a single-cell reference; S1 has no cell types, so every cell was eligible there and no foreign genes exist.
- Only one imaging dataset with cell types (two sections of one breast tumour block) carries the foreign-gene and nucleus-only results.
- Correction tools (cellAdmix, resolVI, SPLIT, MisTIC), smiDE's spatial models, C-SIDE and the ligand-receptor test T7 were not run (software or hardware); the overlap-ratio filter and the neighbour covariate were re-implemented and are not the smiDE package.
- The run was scaled to a machine of 2 cores and 8 GB; the number of sections per dataset, of null clones for the null comparison (E4) and of genes per class was limited accordingly.
- Papers marked '(not read in full)' in the protocol are cited from their abstracts only.
- No dataset author was consulted.
- The selected null is 'approximate', not calibrated on every platform and scenario; the range reached is in gate G3.

## 9. What was not done

| Not done | Why | What it would take |
|---|---|---|
| Dataset D2 | unreachable: processed MERFISH and lineage data are on figshare.com, which this environment's network policy does not allow | Network access to the host, or the files placed under `data/raw/D2/`; then `python run.py` re-admits it |
| Dataset S5 | unreachable: processed files are on pklab.org and original sources on hosts that this environment's network policy does not allow | Network access to the host, or the files placed under `data/raw/S5/`; then `python run.py` re-admits it |
| Dataset D4 | unreachable: the archive is on zenodo.org, which this environment's network policy does not allow | Network access to the host, or the files placed under `data/raw/D4/`; then `python run.py` re-admits it |
| Dataset D3 | missing_coordinates | Network access to the host, or the files placed under `data/raw/D3/`; then `python run.py` re-admits it |
| Dataset S3 | budget: not attempted (tissue-microarray cores; the DATA share was spent on the datasets earlier in the order that could be reached) | Network access to the host, or the files placed under `data/raw/S3/`; then `python run.py` re-admits it |
| Dataset S4 | budget: not attempted | Network access to the host, or the files placed under `data/raw/S4/`; then `python run.py` re-admits it |
| Dataset D7 | unreachable: data location UNVERIFIED and the article page is on a host that this environment's network policy does not allow | Network access to the host, or the files placed under `data/raw/D7/`; then `python run.py` re-admits it |
| E5 fidelity checks and re-analysis (SpaceBar, PEtracer, SPACE-seq, KP-Tracer) | no clone-labelled dataset with per-cell expression was reachable | The raw SpaceBar in-vivo tables (available from its authors on request), figshare and zenodo access for D2 and D4 |
| cellAdmix, resolVI, SPLIT, MisTIC arms | R not installed, no GPU, transcript-level tools not installable here | An R installation and a GPU of 16 GB; the arms are named in `e3.LEVELS` and take a count matrix through `alt_counts` |
| smiDE spatial models and C-SIDE | R not installed | As above; T6 stands in as the model-based comparator |
| Ligand-receptor test T7 | liana not installable within the environment's package set | Install liana; add T7 to `e3.run_section` |
| Slide-tags against Slide-seq contrast | D4 unreachable | zenodo access |
| Misspecification (d), changed eligible mask | not implemented within the budget | A second `prep.prepare` per section with the changed mask |
| N5 (model-based residual null) | not implemented; T6 covers the model-based route | Implementation and its instrument check |
| D5 xenograft positive control and D5 clone labels | per-bead labels exist only in `.rds` files, which the run does not load | The labels as CSV from the depositors |
| E7 applications | conditions of gate G4 not met | Two whole-transcriptome clone-labelled datasets and a calibrated null |
| Sizes of 1,600 cells with real shapes; 400-cell real shapes | lesion templates exist for the 25- and 100-cell classes only | More clone-labelled tissue |
| Sensitivity to the neighbour graph (k-nearest-neighbour variant) and to the number of reference draws B | not run within the session | `graph.knn_graph` exists; rerun E3 on one section per platform with it and with a larger `mc_draws` |
| Sensitivity to the foreign-gene thresholds | only the number of foreign genes at ratios of 0.5% and 5% was recorded (`results/E2/tables/spillover.tsv`); tests were not rerun | Rerun E2 and E3 with the other thresholds |
| Dissociated single-cell references for foreign genes and effective misassignment | not fetched within the DATA share; an in-situ interior reference was used | Fetch the matched references named in the protocol and rerun E2 |
| Label-confidence thresholds for real clones (two thresholds per analysis) | no real clone analysis could be run (E5) | As for E5 |

## Self-assessment

| criterion | met | evidence |
|---|---|---|
| Breadth | yes | sections per platform: Visium 4, Xenium 6, bead array 5 |
| Instrument | yes | 124 of 124 checks passed; the 0 failing test-by-section combinations were dropped from that section's rows, so every reported rate comes from a test that passed on its substrate |
| Real shapes | yes | 117 templates from 2 datasets |
| Mechanism | yes | 2 H3 contrasts computed |
| Remedy | no | null_quality approximate, too_conservative True |
| Positive control | yes | 1 of 2 real-data controls evaluable |
| Re-analysis | no | 0 studies passed a fidelity check |
| Reproducible | no | pytest passed: True; make all from a clean checkout: False (the unit tests and `python run.py --finalise` were executed at the end of the run; `make all` from a clean checkout was not, because raw files were fetched through the session's GEO client and not by workflows/fetch.py. E3 was run twice with the same seeds and gave identical rates (results/E3/tables/rerun_check.json).) |
| No open deviation | no | no threshold changed, but two implementation rules that had been fixed before real data were changed after real data were seen: the exclusion of reference clones that overlap the observed clone (withdrawn after the E4 pilot showed that it inflates the error rate) and the way the instrument check builds its sets for T3 and T4 (repaired after the first E3 run); both are in DEVIATIONS.md |

**5 of 9 criteria met: draft needs additional analyses, listed.**
