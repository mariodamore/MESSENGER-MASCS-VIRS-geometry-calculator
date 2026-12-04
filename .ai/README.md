# About this folder

Project facts for agents, one topic per file. The workflow spec lives in the repo-root
`AGENTS.md`; this folder holds only this project's filled-in facts. Humans edit these
files freely; agents update them per the CLOSE rules in `AGENTS.md`.

## One-liner

Recompute NASA MESSENGER MASCS/VIRS observation geometries using an ESA Mercury DTM
(SPICE DSK) instead of the ellipsoid approximation.

## Seed doc

The human-facing entry point is the repo-root `README.md`: mission and instrument context,
the LPSC 2023 abstract, the 10-step quickstart for fetching MASCS and SPICE data, and the
directory layout inherited from cookiecutter-data-science.

## Files at a glance

| File | What it answers |
|---|---|
| `00_CONSTRAINTS.md` | Hard rules: immutable raw data, read-only kernels, DTM-not-ellipsoid |
| `00_PHILOSOPHY.md` | Why the design is the way it is (currently empty) |
| `02_ROADMAP.md` | Phases done and planned |
| `03_CURRENT_STATUS.md` | Now / next / blocked — the first thing to read |
| `decisions/index.md` | Decision log with one-line summaries |
| `scripts/leansdd-check.py` | Consistency checker — run it, do not read it as knowledge |
