# SPACECLONES: `make all` regenerates every table and figure from data/raw/ (protocol section 12.4).
PY ?= python

.PHONY: all fetch test report clean-results

all: test
	$(PY) run.py

fetch:            ## download the raw files listed in results/manifests/ (needs network access to NCBI and GitHub)
	$(PY) workflows/fetch.py

test:
	$(PY) -m pytest -q tests

report:           ## gates, figures and reports only, from the tables already in results/
	$(PY) run.py --finalise

clean-results:    ## forget every step so that `make all` recomputes from data/raw/
	rm -rf results/E* results/gates data/derived data/processed state.json
