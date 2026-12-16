# Referee report (internal)

Target journal: *Nature Communications* (Article). Precedents read in full for this review, all from that journal:
Squair et al. 2021 (doi:10.1038/s41467-021-25960-2), Zimmerman et al. 2021 (doi:10.1038/s41467-021-21038-1),
Murphy & Skene 2022 (doi:10.1038/s41467-022-35519-4).

## Summary of the submission

The manuscript claims that cells of a clone in a tissue section are spatial pseudoreplicates, so that tests which treat
them as independent reject true nulls far above the nominal rate; that spatial autocorrelation of expression, more than
transcript misassignment, sets the size of the error; and that clone-level replication or a relocation null repairs it.
The design (null clones on real tissue, a negative control of every test, real lesion shapes) is sound and the main
effect is large. The conclusions are, however, less well supported than those of the precedents in this journal.

## Major points

1. **No real clones in the main result.** Every false-positive rate comes from synthetic labels. Squair et al. showed
   false discoveries by re-labelling real control replicates. The Perturb-map sections hold 13 control lesions of one
   genotype: re-label them and count discoveries of a spot-level and of a lesion-level test, transcriptome-wide.
2. **Type I error is reported in isolation.** Murphy & Skene showed for the same debate that methods must be compared
   at equal actual error. The relocation null is called costly (21.8% against 32.4% power), but the naive test's power
   is measured at three times its nominal size. Report power at matched actual error (ROC).
3. **The recommended remedy has no power analysis.** Clones as replicates is supported by one error rate (4.8%).
   Zimmerman et al. gave power by number of units and cells per unit. Readers need the same: how many clones, and
   what do more cells per clone buy?
4. **Consequences are not in the reader's units.** Give discoveries per clone after multiple-testing correction, not
   only per-test rates.
5. **Scope.** The mechanism analysis rests on two sections of one tumour block; real clone labels with expression come
   from one study. Title and abstract promise "calibrated inference"; the null passed only a looser band and confirmed
   one of four known lesions. Claims and title should match.
6. **Presentation.** Hypothesis codes, "gates", "fixed rule", dataset and test codes, and remarks on what was or was
   not read belong to a laboratory notebook. The journal expects Introduction, Results with informative subheadings,
   Discussion, Methods with a statistics section, data and code availability, about 5,000 words of main text and an
   abstract of about 150 words.

## Minor points

- State the unit of replication and n in every legend; legends within 350 words.
- Explain why power differs so much by platform (55% on Visium, 10.5% on Xenium).
- Define compactness, foreign genes and effective sample size at first use.
- The toy model can be shortened; real data should carry the argument.
- Cite the single-cell pseudoreplication literature that this work extends.

## Revision plan (all feasible with the data in hand)

A. Re-label control lesions (all 715 splits of 13 lesions into 4 and 9); spot-level against lesion-level tests.
B. ROC and power at matched actual error for label permutation and the relocation nulls, same clones.
C. Power of clone-level tests by number of clones and cells per clone, one-against-rest and group designs.
D. Rewrite for the journal; retitle; restructure; new Figures 7 and 8; references re-checked.
