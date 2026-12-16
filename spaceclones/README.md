# SPACECLONES

Do clone-level tests in spatial transcriptomics hold their error rate when clones are spatial patches and
transcripts are misassigned? This directory holds one complete, autonomous run of the SPACECLONES protocol
(version 2.0, `../SPACECLONES_PROJECT.md`): code, configuration, result tables, figures and reports.

## Where to start

| File | What it is |
|---|---|
| `reports/MANUSCRIPT.md` | The draft article, generated from the result tables |
| `reports/claims.tsv` | Every number in the manuscript with its source table and row |
| `reports/FINAL_REPORT.md` | What ran, the data, the gates and verdicts, deviations, limitations, self-assessment |
| `reports/DEVIATIONS.md` | Every departure from the protocol, with its reason |
| `reports/HANDOVER.md` | What a person must check before anything is shared or submitted |
| `results/gates/G*.json` | The inputs, thresholds and verdict of each logical gate |
| `state.json` | Step status, budget, verdicts, flags, outcome |

## Layout

```
run.py                controller: `python run.py` runs or resumes everything; `--finalise` rebuilds gates, figures, reports
config.yaml           seeds, budgets, fixed parameters
src/spaceclones/      library: graphs, clone geometry and null-clone generators, tests (stats.py), nulls, gates, figures, reports
workflows/            one file per experiment (e0 ... e6, e3b), admission (data.py), drivers, fetch.py
tests/                pytest unit and regression tests
results/              admission.tsv, manifests/, E*/tables and figures, gates/
reports/              manuscript, final report, claims, deviations, hand-over, environment
data/                 raw and processed data (not in the repository)
```

## Reproducing

```
conda env create -f environment.yml && conda activate spaceclones
make fetch     # downloads the raw files listed in results/manifests/ (about 19 GB from NCBI GEO, plus the SpaceBar repository from GitHub)
make all       # unit tests, then every experiment, gate, figure and report
make report    # gates, figures and reports only, from the tables in results/
```

The recorded run used 2 cores and 8 GB of memory; the scale ladder of experiment E3 adapts the design to
the budget in `config.yaml`. All random streams derive from the seed in `config.yaml` and the section name.

## Rules the run kept

Depositor files are treated as data: no code from a data deposit is executed and no format that can run code
when loaded (pickle, `.rds`, notebooks) is opened. The run used no credentials, contacted no one and
published nothing; this repository is its only output.

## Revised manuscript

`reports/MANUSCRIPT.pdf` is the revised manuscript. It is built by `make paper` from `paper/tex/` with numbers taken from `reports/claims.tsv` and `reports/claims_revision.tsv`; the analyses added in revision are in `workflows/rev.py` (tables in `results/R1` to `results/R3`). `reports/REVIEW.md` is the referee report that the revision answers, and the last section of `reports/DEVIATIONS.md` records what changed. `reports/MANUSCRIPT.md` is the draft written at the end of the run and is superseded.
