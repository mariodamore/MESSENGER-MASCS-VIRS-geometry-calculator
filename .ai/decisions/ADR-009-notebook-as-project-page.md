# ADR-009: The example notebook is the published project page
- **Status:** Active, **partly superseded 2026-12-09** — see the amendment below
- **Date:** 2026-12-05
- **Scope:** `notebooks/*`, `docs/*`, `Makefile`
- **Author:** Lean SDD session 2026-12-05

## Amendment (2026-12-09) — the notebook is a worked example, not the homepage

The site grew a real landing page (`index.qmd`, ADR-013 as amended the same day), so the
part of this ADR that made the notebook `docs/index.html` no longer holds. What survives,
and what does not:

| This ADR said | Since 2026-12-09 |
|---|---|
| the notebook **is** the project page, published as `docs/index.html` | `index.qmd` is the homepage; the notebook renders to `notebooks/SPICE_MASCS_VIRS.html` as one page among several |
| one notebook | two, one per channel: `SPICE_MASCS_VIRS` and `SPICE_MASCS_UVVS` (ADR-014), each owning its own `notebooks/output/<name>/` subfolder |
| `make page` = `page-sync` → `page-run` → `page-html` | `page-html` is **deleted**; `make page` = `page-sync` → `page-run` → `docs`, and `docs` is the Quarto site |
| the collapsible nbconvert template in `notebooks/templates/collapsible/` | gone — deleted on ADR-013's activation (2026-12-06); Quarto renders the notebook page with its own `code-fold` UI |

Everything else stands and is still enforced: the `.py` is the source of truth and the
`.ipynb` a committed build product; kernels resolve through `msgmascsgeo.kernels` with no
hard-coded machine path; the terrain model is discovered, never hard-coded, and run B is
skipped with a printed message rather than silently falling back to the ellipsoid; the
swept-iFOV hull is drawn over the delivered diamond and published as its own GeoJSON layer;
each notebook owns an output subfolder with a `summary.json`.

The verification checklist below was executed against the pre-amendment build. The checks
that reference `docs/index.html`, `page-html` or the collapsible template are obsolete; the
rest (clean execution, no `furnsh` of a literal path, DSK discovery, the swept-layer
GeoJSON) still describe what the notebooks must do and were re-run for both notebooks on
2026-12-09.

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
serves `docs/` with Jekyll disabled. The three steps are separate targets — `page-sync`
(jupytext), `page-run` (execute), `page-html` (render) — because only the middle one needs
kernels and data, and the page should be re-renderable from a committed notebook anywhere.

The page is read, not run, so code cells are **collapsed by default** and outputs stay
visible: `notebooks/templates/collapsible/` extends nbconvert's `lab` template with inline
CSS and vanilla JS (per-cell toggle, show/hide all, choice remembered in the browser). No
theme, no build step, no CDN — the published page stays one self-contained file.

The notebook runs one footprint construction twice, so the two results differ by topography
and nothing else:

| run | surface model | role |
|---|---|---|
| A | `ELLIPSOID` | fidelity check against the delivered `TARGET_*_SET` |
| B | `DSK/UNPRIORITIZED/SURFACES = "199"` | the update this project contributes |

Five points draw a diamond, and the LBL stores five points, so both the delivered footprint
and the modelled one are diamonds. What the instrument actually illuminated during `INT_TIME`
is the union of the iFOV over the integration — a stadium. The page overlays it on both
diamonds and publishes it as its own GeoJSON layer, because the difference is not a detail:
the diamond covers 58% of the swept area (median 1.90 vs 3.28 km²) with the same centre, the
same two extents and the same bounding box.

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
- `make page` MUST chain `page-sync` → `page-run` → `page-html`: regenerate
  `notebooks/SPICE_MASCS.ipynb` from `notebooks/SPICE_MASCS.py`, execute it in place, and write
  `docs/index.html`. The `.py` is the source of truth; the `.ipynb` is a build product that is
  committed so GitHub can render it. `page-sync` and `page-html` MUST NOT need kernels or PDS
  data, so the page can be re-rendered from a committed notebook on any machine.
- `docs/index.html` MUST be rendered with the `collapsible` template
  (`notebooks/templates/collapsible/`, passed via `--TemplateExporter.extra_template_basedirs`):
  code cells collapsed by default, outputs always visible, a per-cell toggle and a
  show/hide-all bar, the choice remembered in `localStorage`, everything expanded for print.
  The template MUST add no dependency beyond nbconvert's own — no theme, no CDN, no build step.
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
- The notebook MUST draw the swept iFOV — the convex hull of the FOV ring at `t0` and at
  `t0 + T`, rings sampled every `HULL_RAY_STRIDE` rays, under 1 m off the true outline — over
  the delivered and modelled diamonds, and MUST publish it as a `swept_footprints_<model>.geojson`
  layer alongside the diamond layers.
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
- Negative: the collapsible template hooks nbconvert's `lab` template by block name
  (`html_head_css`, `footer_js`) and its cell classes (`jp-CodeCell`, `jp-Cell-inputWrapper`).
  A nbconvert major that renames them yields a page with no toggles and no error — the
  `mascs-code-toggle` grep is the tripwire.
- **Flag for the human:** ADR-007's verification greps for `geometry_intersect` and expects
  no hits outside `.ai/decisions/`. `msgmascsgeo/spicefuncs.py` now has a second consumer of
  it — `sis_footprint()` — and the notebook has one (`measure()`). ADR-007 already plans to
  migrate the notebook, but it was written before `sis_footprint` existed, so its grep will
  now fail on the package too. Either ADR-007's specification is extended to cover
  `sis_footprint`'s internals, or `sis_footprint` moves to the new API in the same commit.
- Note: this notebook removes the last `row_to_shape()` call site, which is one of the two
  deletions ADR-007 requires.

## Verification
Executed 2026-12-05 on the dev machine (conda env `datascience`, ellipsoid only) and on the
cluster volume (`mertis`, both surface models). The cluster run predates the swept-iFOV
overlay and the basemap, so one `MASCS_DSK=… make page` there is still needed to publish
run B with the current figures.

- [x] `make page PYTHON_INTERPRETER=$(which python)` → exits 0, writes `docs/index.html`
      (dev machine 4 inlined PNGs, cluster 5 with both runs)
- [x] `make page-html` alone, with no kernels loaded and nothing executed → exits 0 and
      rewrites `docs/index.html` from the committed notebook
- [x] `grep -c 'data:image/png;base64' docs/index.html` → 4 here, 5 with the terrain model
- [x] `grep -c 'Traceback' docs/index.html` → 0 (the notebook executed clean)
- [x] `grep -c 'mascs-code-toggle' docs/index.html` → 5 (the collapsible template was used,
      not the stock `lab` one)
- [x] `test -f docs/.nojekyll` → exit 0 (also re-created by `make page-html`, so a wiped
      `docs/` rebuilds completely)
- [x] `grep -n "furnsh" notebooks/SPICE_MASCS.py` → one hit, loading `DERIVED_METAKERNEL`; no
      literal kernel path is ever handed to SPICE
- [x] `grep -n "/home/" notebooks/SPICE_MASCS.py` → no hits (no user directories; the cluster
      root survives only as a `find_dsk()` search candidate)
- [x] `python -c "import json;print(json.load(open('notebooks/output/SPICE_MASCS/summary.json'))['parameters']['surface_methods'])"`
      → `['ELLIPSOID']` and a printed skip without the terrain model,
      `['ELLIPSOID', 'DSK/UNPRIORITIZED/SURFACES = "199"']` with it
- [x] run B executed on the cluster volume: centre shift DSK−ellipsoid mean 0.286 km,
      median 0.144 km, max 1.63 km; reproduction stays at 0.145–0.152 km median
- [x] `notebooks/output/SPICE_MASCS/swept_footprints_ellipsoid.geojson` exists, 421 rows;
      the swept union is 3.28 km² median against the diamond's 1.90 km²
- [x] the injected JS, run against a stub DOM (`deno`): 23/23 — one toggle per code cell,
      collapsed by default, label and `aria-expanded` track the state, `In [ ]:` cells show no
      count, show-all/hide-all persist, a stored preference is honoured on reload
- [ ] `manual:` on the cluster — `MASCS_DSK=<path>/mercury_m*.bds make page` → the page shows
      run B, the centre-shift line, and the DSK-minus-ellipsoid table (altitude, incidence,
      emission, local solar time) **over the basemap and with the swept hull**: the
      2026-12-05 cluster run predates both
- [ ] `manual:` open the published site → the notebook renders with figures, not as source,
      and the code cells expand on click

### Terrain-model discovery on the cluster volume (2026-12-05)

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
