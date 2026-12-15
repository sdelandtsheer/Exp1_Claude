# Hand-over

For the person who receives this run. The run contacted no one and published nothing.

1. Read `MANUSCRIPT.md` against `claims.tsv`: every number in the text has a row there with its source table.
2. Check every reference marked "(not read in full)" in the manuscript's reference list against the paper before relying on a detail.
3. Literature check (EL): status done, pre-empted: False, judged from abstracts only. Read these before claiming novelty: Yang 2026, bioRxiv: lineage labels in spatial data and 'lineage-coupled expression changes'; the abstract names no spatial null for clones; Darvish Shafighi 2026, Bioinformatics: differential expression between clones in spot-level spatial data with a Bayesian criterion; the abstract names no spatial null; Xue 2026, bioRxiv: tests the spatial coherence of clones by spatial autocorrelation; that is a test of clone geometry, not a geometry-preserving null for expression; Lin 2026, bioRxiv: infers clones from heritable expression in spatial data, so inferred clones would inherit spatial structure of expression; no null for clone-level tests in the abstract; Li 2026, bioRxiv: a further clone-labelled spatial dataset type; no test or null in the abstract.
4. Resolve the licences recorded at admission before sharing derived data (D1: none stated; S1: none stated (GEO); D5: none stated (GEO); S2: none stated (GEO); D6: none stated (GEO)). No raw or processed data are in the repository; result tables hold only aggregate rates.
5. Before any preprint, write to the authors of the datasets used (SpaceBar, Perturb-map, SUMMIT, the two Xenium studies), sharing the relevant tables. E5 re-analysed no study, but the manuscript reads SpaceBar's published score tables and the Perturb-map lesions.
6. Decide authorship, venue, and the disclosure of AI use that the venue requires. The Methods state that an autonomous AI agent planned and executed the analysis.
7. Only then deposit code or submit.

## Flags of this run

- synthetic_shapes_only: False
- no_foreign_genes: False
- corrections_sufficient: False
- null_quality: approximate
- selected_null: N3
- too_conservative: True
- preempted: False
- verdict H1: refuted
- verdict H2: supported
- verdict H3: inconclusive
- verdict H4: inconclusive
- verdict H5: not_evaluable

## What to check first

- The verdict of gate G1 (H1) rests on in-vitro barcode clusters; see DEVIATIONS.md.
- Borderline flags in `results/gates/G1.json` and `G2.json`.
- The depth-matched arm of E3 (whole-cell counts thinned to nucleus depth) and the variance-inflation supplement were added to the protocol's design; they enter no gate.
- E6 takes Perturb-map lesions labelled 'KP' as control lesions. This was inferred from the depositors' annotation; the paper was not read in full. Confirm it.
- `results/E1/tables/shape_templates.parquet` holds relative cell coordinates of the real clones used as shapes (D1, D6; no licence stated). Remove it from the repository if a licence turns out to forbid redistribution; E1 regenerates it.
- The statement that SpaceBar's in-vitro sample was fixed after one to two divisions comes from the Methods of the published paper (read in full).
- The selection rule of gate G3 pools clone sizes; `results/gates/G3.json` (range_by_size, size_specific_violation) shows the rates by size.
