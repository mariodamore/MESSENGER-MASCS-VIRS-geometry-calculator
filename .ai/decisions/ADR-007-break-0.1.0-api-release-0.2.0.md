# ADR-007: Break the 0.1.0 API, release 0.2.0
- **Status:** Active
- **Date:** 2026-12-04
- **Scope:** `msgmascsgeo/*`, `notebooks/*`, `pyproject.toml`
- **Author:** Lean SDD session 2026-12-04

## Context
`msgmascsgeo` 0.1.0 is citable (DOI 10.5281/zenodo.7778374) and its entire public surface is
two functions: `geometry_intersect()` with 11 positional parameters and `row_to_shape()` with
a 12-parameter keyword tail. The new API (ADR-003..006) has a different shape — config object
in, field list in, dataset out — and no signature mapping onto the old calls.

Keeping the old names working means keeping the old parameter order alive, which is the thing
being removed. The human chose a clean break.

Two latent defects live only in the old code and disappear with it: `row_to_shape()` calls
`rich.print()` and `ipdb.set_trace()` on its `KeyError` path with neither imported, so that
branch raises `NameError` instead of reporting; and `calculated_cols` contains `'tarang '`
with a trailing space, so that column never matches and its statistics are silently absent.

## Decision
No compatibility layer. Delete `geometry_intersect()` and `row_to_shape()`, ship the new API,
and bump to 0.2.0.

The 0.1.0 code stays reachable through the existing git tags
(`first_release_DOI_generation`, `minimal_working_example`, `updated_sources_docs_links`), so
the DOI resolves to reproducible source without a compatibility shim in the tree.

## Resulting Specification
- `msgmascsgeo.spicefuncs.geometry_intersect` and `msgmascsgeo.spicefuncs.row_to_shape` MUST
  be removed; no aliases, no deprecation shims.
- `msgmascsgeo.__version__` and `pyproject.toml` MUST both read `0.2.0` before the release
  commit, and MUST agree.
- `notebooks/SPICE_MASCS.ipynb` MUST run against the new API in the same commit that removes
  the old one; the notebook is the worked example of the new API, not a legacy artifact.
- The README quickstart MUST show the new call sequence; the old 11-positional-argument
  snippet MUST NOT remain anywhere in the repo.
- The release commit MUST tag the tree so the 0.2.0 API is citable, and MUST record in the
  release notes that 0.2.0 is not source-compatible with 0.1.0.
- `requirements.txt` MUST be reconciled at the same time: it currently lists `osgeo` (a
  conda-forge GDAL artifact, not a PyPI name) and `msgmascsgeo` itself, so a plain
  `pip install -r requirements.txt` cannot succeed.

## Alternatives Considered
- Deprecated wrappers for one release: rejected by the human — keeps the positional signature
  alive, which is the API being retired, and the DOI version is already pinned by tags.
- Wrappers without warnings: rejected — an undocumented grace period invites silent breakage
  in downstream scripts, which is worse than an honest break.

## Consequences
- Positive: one API, no dead parameter orders, the notebook and library cannot drift apart.
- Negative: any external script calling the old functions breaks on upgrade. Known consumers
  are this repo's notebook and the author's own analysis directories under
  `~/Insync/.../Work/python/mascs/`, which are not tracked here and will need manual updating.
- Negative: the two latent bugs are removed rather than fixed, so if any behaviour depended on
  the `KeyError` path being reachable, that changes silently. ADR-002's golden fixture is what
  limits this risk.

## Verification

Human approval 2026-12-07 (all six flips together). All Verification checks
executed: kernel-free at implementation, Tier-2 on the cluster 2026-12-07
(see the index row and 03_CURRENT_STATUS for what the run fixed).
- [x] `python -c "import msgmascsgeo.spicefuncs as m; m.geometry_intersect"` → AttributeError (2026-12-06) → raises `AttributeError`
- [x] `python -c "import msgmascsgeo; print(msgmascsgeo.__version__)"` → 0.2.0, matches pyproject.toml (2026-12-06) → `0.2.0`, matching `pyproject.toml`
- [x] `grep -rn "geometry_intersect\|row_to_shape" --include=*.py --include=*.ipynb
      --include=*.md .` → no hits outside `.ai/decisions/`, git history, and the
      migration commit's own diff. **Amended 2026-12-06:** the original check was
      written when only `spicefuncs.py` used the API; `sis_footprint()`
      (added 2026-12-04), both notebooks, and a provenance string in
      `manifest.py` now reference it too — 13 call/mention sites across 5 files
      at last count. The removal commit must delete or rewrite ALL of them:
      `spicefuncs.geometry_intersect` + `row_to_shape` (the definitions),
      `sis_footprint`'s internal call (it becomes the core of the new
      `geometry_intersect`-replacement, per ADR-003's registry), both notebooks'
      direct `geometry_intersect` calls and the `row_to_shape` docstring
      mention, and the `manifest.py` GEOMETRY_DEFAULTS source string. The check
      passes only when the grep is clean.
- [x] `python -m pytest tests -q` → 81 passed against the new API (2026-12-06)
- [ ] `manual:` execute `notebooks/SPICE_MASCS.ipynb` end to end with kernels installed → completes and reproduces the golden fixture within ADR-002 tolerances

## Waiver
None.

_Last updated: 2026-12-06 @ bddd4cc_
