# ADR-009: The example notebook is the published project page
- **Status:** Active
- **Date:** 2026-12-05
- **Scope:** `notebooks/*`, `docs/*`, `Makefile`
- **Author:** Lean SDD session 2026-12-05

## Context
`README.md` was the only documentation and `docs/` was the untouched cookiecutter Sphinx
skeleton (never configured, never built). The project's evidence is a notebook, and a
notebook rendered on GitHub is a poor read: no figures at readable size, no narrative flow.

`notebooks/SPICE_MASCS.ipynb` had also drifted: it was last executed 2023-03-29, while its
jupytext pair `notebooks/SPICE_MASCS.py` carried this month's repairs (the `getfov`
unpacking, `SPARE_*` dropped by prefix, the units-safe `spectrum_et`). Publishing it as it
stood would have put known-broken code on the project's front page. It also hard-coded a
cluster-only metakernel path (`/lro3/mess_damo/...`), so it could not run anywhere else.

The page has to answer the question the project exists to answer, which is two questions in
one: can we reproduce what the PDS delivered, and what does the terrain model change. Those
need the same computation run on two surface models.

## Decision
`notebooks/SPICE_MASCS.ipynb` **is** the project page. `make page` regenerates it from its
jupytext pair, executes it, and publishes the result as `docs/index.html`; GitHub Pages
serves `docs/` with Jekyll disabled.

The notebook runs one footprint construction twice, so the two results differ by topography
and nothing else:

| run | surface model | role |
|---|---|---|
| A | `ELLIPSOID` | fidelity check against the delivered `TARGET_*_SET` |
| B | `DSK/UNPRIORITIZED/SURFACES = "199"` | the update this project contributes |

The terrain model is **discovered, never hard-coded**: `MASCS_DSK` names the exact file if
set, otherwise the cloned ESA tree in the repo is searched, then the cluster copy. When no
terrain model is found, run B is **skipped with a message printed on the page** — the
ellipsoid is never presented as a substitute for it.

Kernel resolution goes through `msgmascsgeo.kernels.build_specs` (ADR-008): the source
metakernel is an input that is never edited, missing entries are dropped from a derived copy
written under `notebooks/output/`, and the short symlink is created if absent. No notebook
may carry an absolute path to a machine.

Each notebook owns a subfolder of `notebooks/output/`: two notebooks writing the same
`summary.json` is a reproducibility trap, and this one did happen.

## Resulting Specification
- `make page` MUST regenerate `notebooks/SPICE_MASCS.ipynb` from `notebooks/SPICE_MASCS.py`,
  execute it in place, and write `docs/index.html`. The `.py` is the source of truth; the
  `.ipynb` is a build product that is committed so GitHub can render it.
- `docs/.nojekyll` MUST exist. nbconvert output is self-contained HTML and must be served
  byte-for-byte; a Jekyll build would process it for no benefit.
- The notebook MUST resolve kernels portably: `find_repo()` walking up from the working
  directory, `msgmascsgeo.kernels` for the load plan, and nothing loaded from a hard-coded
  location — a host root may appear only as a *candidate* that `find_dsk()` searches, never as
  a path handed to `furnsh`.
- The terrain model MUST be discovered via `MASCS_DSK` → cloned ESA tree → cluster copy, and
  passed as `build_specs(dsk=...)`, which is the only thing that writes a derived metakernel.
- When no terrain model is present the notebook MUST still complete, MUST print that run B
  was skipped and how to enable it, and MUST NOT label an ellipsoid-only result as the
  updated geometry.
- The notebook MUST NOT use `spicefuncs.row_to_shape()` (it produces the instantaneous iFOV
  union, which is not what the product delivers). It does use `geometry_intersect` and
  `sis_footprint` — see Consequences for what that means for ADR-007.
- Outputs go to `notebooks/output/SPICE_MASCS/` (gitignored), including a `summary.json`
  with every parameter used, so the numbers on the page can be traced.

## Alternatives Considered
- **Publish the 2023 notebook as executed**: rejected — it shows the pre-repair code and the
  instantaneous-FOV union as if it were the delivered footprint.
- **GitHub Actions building the page on push**: rejected for now — the notebook needs SPICE
  kernels and PDS data that are not in the repository (ADR-008 forbids committing kernels),
  and the DSK run has to happen where the terrain model is. A CI build would silently
  publish the ellipsoid-only page. Revisit if the fixtures shrink or a self-hosted runner
  with the kernel tree exists.
- **Sphinx in `docs/`**: rejected — a second documentation system for one worked example,
  and it would fight the generated HTML for the same folder. The skeleton is left in place,
  inert and unbuilt.
- **Jekyll theme for the HTML**: rejected — nbconvert output is standalone; a theme adds a
  build step and can drop the inlined assets.

## Consequences
- Positive: the page and the code cannot drift apart, because the page is the executed code.
- Positive: the reproduction and the update sit side by side, which is the argument the LPSC
  abstract makes in prose.
- Positive: the notebook now runs on the laptop and on the cluster from the same source.
- Negative: `docs/index.html` (~0.6 MB, figures inlined) is a committed build product; it
  changes whenever the notebook is re-executed, so review diffs of it are noise.
- Negative: the page is only as current as the last `make page`. Nothing enforces it.
- **Flag for the human:** ADR-007's verification greps for `geometry_intersect` and expects
  no hits outside `.ai/decisions/`. `msgmascsgeo/spicefuncs.py` now has a second consumer of
  it — `sis_footprint()` — and the notebook has one (`measure()`). ADR-007 already plans to
  migrate the notebook, but it was written before `sis_footprint` existed, so its grep will
  now fail on the package too. Either ADR-007's specification is extended to cover
  `sis_footprint`'s internals, or `sis_footprint` moves to the new API in the same commit.
- Note: this notebook removes the last `row_to_shape()` call site, which is one of the two
  deletions ADR-007 requires.

## Verification
- [x] `make page PYTHON_INTERPRETER=...` → exits 0, writes `docs/index.html`
      (2026-12-05, mertis env, both runs)
- [x] `grep -c 'data:image/png;base64' docs/index.html` → 5 (>= 3, figures inlined)
- [x] `grep -c 'Traceback' docs/index.html` → 0
- [x] `test -f docs/.nojekyll` → exit 0 (now created by `make page` itself, so a wiped
      `docs/` rebuilds completely)
- [x] `grep -n "furnsh" notebooks/SPICE_MASCS.py` → one hit, loading `DERIVED_METAKERNEL`
- [x] `grep -n "/home/" notebooks/SPICE_MASCS.py` → no hits
- [x] `summary.json` `surface_methods` → `['ELLIPSOID', 'DSK/UNPRIORITIZED/SURFACES = "199"']`
      with the terrain model; `['ELLIPSOID']` and a printed skip message without
- [x] run B executed on the cluster volume: centre shift DSK−ellipsoid mean 0.286 km,
      median 0.144 km, max 1.63 km; reproduction stays at 0.145–0.152 km median
- [ ] `manual:` open the published site → the notebook renders with figures, not as source

### Terrain-model discovery on this filesystem (2026-12-05)

Two measured traps shape `find_dsk()` / the notebook's DSK handling:

- `Path.rglob` and `os.walk` both return **empty** when started at a volume root on
  this filesystem (`/lro3/mess_damo/messsp_1000`), while a deeper start or
  `glob.glob(..., recursive=True)` works. The cluster copy is therefore searched
  with `glob`, not `rglob`.
- The terrain model on the cluster is reached through a symlink
  (`data/dsk -> esa_generic_spice_kernels/kernels/dsk`); its real path is 86
  characters, over SPICE's ~80-char text-metakernel limit and outside the kernel
  root, so `build_specs` would reject it. The notebook shortens it with a symlink
  in `/tmp`, and `_apply_dsk_override` uses the path **as given** (never
  `.resolve()`d) so a short link survives.

## Waiver
Overrides part of `00_CONSTRAINTS.md` → Forbidden Patterns:

> **Never fall back to the bare ellipsoid for geometry.** Computing intersection geometry
> without the ESA DSK terrain model defeats the purpose of this work; the DTM-corrected
> result is the deliverable.

Scope of the exception: run A computes on the ellipsoid **on purpose**, because the delivered
CDR geometry was computed that way and reproducing it requires the same surface model. It is
a fidelity baseline, labelled as such on the page. It must never be the only result, and
never presented as the updated geometry: when the terrain model is absent the notebook says
so in the place where run B's numbers would be. The deliverable remains the DTM-corrected
result.

_Last updated: 2026-12-05 @ 05f7a25_
