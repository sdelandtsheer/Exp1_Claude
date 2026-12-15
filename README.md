# SPACECLONES — experiment 1

This repository holds one self-contained research task for an autonomous coding agent: test whether clone geometry and transcript misassignment confound clone-level inference in spatial transcriptomics.

## Files

- `SPACECLONES_PROJECT.md`: the complete protocol (version 2.0, autonomous). It is the only source of instructions for the work.
- `AGENTS.md` and `CLAUDE.md`: the same short note for the agent, pointing to the protocol.
- `spaceclones_toy_reference.py` and `toy_reference_expected.json`: the toy simulation of the protocol's Appendix A and its expected output, as files, for experiment E0.

## Status

Nothing has been run yet. The only result so far is the toy simulation described in section 3 of the protocol.

When a run finishes, its outcome is in `spaceclones/reports/FINAL_REPORT.md`, the manuscript draft in `spaceclones/reports/MANUSCRIPT.md`, and the list of checks left for a person in `spaceclones/reports/HANDOVER.md`.

## Running the toy alone

```
python spaceclones_toy_reference.py
```

It needs numpy and scipy, uses one core, and takes about two minutes. Its output should match `toy_reference_expected.json` (exactly with numpy 2.5.3 and scipy 1.18.1; within the tolerances of experiment E0 otherwise).
