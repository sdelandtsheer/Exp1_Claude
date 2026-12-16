# SPACECLONES: `make all` regenerates every table and figure from data/raw/ (protocol section 12.4).
PY ?= python

.PHONY: all fetch test report paper clean-results

all: test
	$(PY) run.py

fetch:            ## download the raw files listed in results/manifests/ (needs network access to NCBI and GitHub)
	$(PY) workflows/fetch.py

test:
	$(PY) -m pytest -q tests

report:           ## gates, figures and reports only, from the tables already in results/
	$(PY) run.py --finalise

paper:            ## reports/MANUSCRIPT.pdf from paper/tex and the registered numbers (needs pdflatex)
	$(PY) paper/build.py

clean-results:    ## forget every step so that `make all` recomputes from data/raw/
	rm -rf results/E* results/gates data/derived data/processed state.json
