# ADR-013: Quarto documentation site around the notebook page
- **Status:** Active, **amended 2026-12-09** — see the amendment at the end
- **Date:** 2026-12-06
- **Scope:** `_quarto.yml`, `index.qmd`, `virs.qmd`, `uvvs.qmd`, `cli.qmd`,
  `reference/`, `Makefile`, `docs/*`
- **Author:** session (2026-12-06, human request)

## Amendment (2026-12-09) — a written landing page, and a page per channel

The rule "the landing page stays the executed notebook" is **reversed**: the
homepage is now `index.qmd`, a written page (the problem, install, three-command
usage, the two channels with their FOV figures), and the executed notebooks are
two pages among several. Reasons, in order of weight:

1. A notebook cannot open with the *problem*. The repo's own summary — five
   delivered points where the instrument swept a stadium, parameters at one
   point instead of across the footprint, no local time, an ellipsoid where
   there is terrain — needs prose, and a reader meeting the project for the
   first time needs it before a 421-row granule.
2. There are now **two** channels (ADR-014 added UVVS). One notebook cannot be
   the homepage for both, and a notebook per channel wants a page that puts them
   side by side.
3. The documentation had to carry its **source citations**. The channel pages
   (`virs.qmd`, `uvvs.qmd`) link every claim to the document section in the
   `messmas_2101` published set, which is what makes the model auditable; a
   notebook body is the wrong place for that.

What changed concretely:

| Before | After 2026-12-09 |
|---|---|
| `make page-html` staged `notebooks/SPICE_MASCS.ipynb` as `/index.ipynb` | target **deleted**; `make page-stage` now copies the two executed notebooks into `worked_examples/` (gitignored), which is what the site renders |
| `docs/index.html` = the rendered notebook | `docs/index.html` = rendered `index.qmd`; the notebooks render to `docs/worked_examples/SPICE_MASCS_VIRS.html` and `.../SPICE_MASCS_UVVS.html` |
| one notebook, one CLI page, the API reference | + `virs.qmd`, `uvvs.qmd`; navbar Home / VIRS / UVVS / CLI / API, sidebar "The two channels" and "Worked examples" |
| `make docs` = stage notebook + quartodoc + render | `make docs` = `page-stage` + quartodoc + render |

### Why the notebooks are staged, not rendered in place

Measured on quarto (conda build, CSPICE-era N0067 env, 2026-12-09): **an `.ipynb`
that has a same-stem `.py` beside it is silently dropped from a Quarto project
render** — Quarto assumes the script is the source and the notebook its build
product — **and the `.py` is not rendered either**. The entry stays in
`project.render`, produces no output, produces no warning, and `quarto render`
exits 0; the only symptom is that the sidebar links point at pages that were
never written. Verified by A/B probes in the same directory: `zz_probe.qmd`
renders, `nb_probe2.ipynb` (no `.py`) renders, `nb_probe3.ipynb` + `nb_probe3.py`
renders nothing.

Since the `.py`-is-the-source rule is the project's own (ADR-009 as amended), the
pair stays, and the site renders a copy: `make page-stage` copies
`notebooks/SPICE_MASCS_{VIRS,UVVS}.ipynb` into `worked_examples/`, which has no
`.py` beside it. The copy is a copy — nothing is executed at render time, so the
site still builds without kernels or data. `docs-render` depends on `page-stage`
and fails loudly if a notebook is missing.

Two related build traps fixed the same day:

- `docs-render` ran `-quarto render` (leading dash: ignore errors). A YAML front
  matter error then wiped `docs/` and left only `.nojekyll`, with `make docs`
  reporting success. The dash is gone.
- `toc:` in a page's front matter must be a boolean in this Quarto version; a
  `toc: {title: ...}` mapping fails validation and takes the whole render down.
  The TOC title is `toc-title:` in `_quarto.yml` now.

The rest of this ADR stands unchanged: quartodoc generates the API reference
from docstrings and nothing there is hand-written; the render never executes a
notebook, so the site builds from committed artifacts without kernels or data;
GitHub Pages still serves `docs/` with `.nojekyll`.

## Context

ADR-009 publishes exactly one page: `notebooks/SPICE_MASCS.ipynb` rendered by
nbconvert into `docs/index.html`. The project has since grown a CLI with four
verbs (`fetch-kernels`, `show-defaults`, `lbl-inspect`, `time-extract`), a
PDS3 label reader and a kernel-acquisition layer, none of which have any
documentation surface. The configuration and style to adopt come from the
mertisreader project (`_quarto.yml` with quartodoc).

## Decision

- The documentation is a **Quarto website** rendered into `docs/`, configured
  in `_quarto.yml` copied from mertisreader (themes superhero/litera, floating
  sidebar, navbar with search).
- The **landing page stays the executed notebook**: `make page-html` stages
  `notebooks/SPICE_MASCS.ipynb` as `/index.ipynb` (repo root, gitignored) and
  Quarto renders it as `docs/index.html`. The notebook is never executed at
  render time, so the page re-renders anywhere from the committed notebook.
- **quartodoc** generates `reference/*.qmd` from the package docstrings
  (sections: Geometry, Kernels, PDS labels, Run manifest); a `cli.qmd` page
  summarises the CLI verbs.
- `make docs` = stage notebook + quartodoc build + quarto render; `make page`
  = `page-sync page-run page-html docs` as before. GitHub Pages deployment is
  unchanged (`docs/`, `.nojekyll`).
- The collapsible-code-cell nbconvert template (ADR-009) is **replaced** by
  Quarto's `code-fold: show`; `notebooks/templates/` becomes unused.

## Resulting Specification

- `docs/index.html` must be the rendered executed notebook, regenerated by
  `make docs` without a kernel pool or data present.
- `make docs` must not execute the notebook and must not need the SPICE
  kernels.
- The API reference must be generated from docstrings (`quartodoc build`),
  never hand-written.
- Rendering must work from a clean checkout given: quarto, quartodoc, the
  committed `notebooks/SPICE_MASCS.ipynb`, and nothing else.

## Alternatives Considered

- Keep nbconvert page + restore-after-render: rejected — Quarto would
  overwrite `docs/index.html` and the Makefile would carry a fragile
  git-checkout hack; letting Quarto own the page is one toolchain.
- Render from the `.py` percent source via the jupytext engine: rejected —
  adds jupytext + jupyter as render-time dependencies when the executed
  `.ipynb` is already committed.
- nbconvert-only page + hand-written API docs: rejected — the API would rot.

## Consequences

- Positive: one documentation surface for the notebook, the CLI and the
  package internals; API docs generated from source; search included.
- Negative: quarto + quartodoc are now docs-build requirements (quartodoc
  also pins a working pydantic); figure output moves from inlined base64 to
  `docs/index_files/`, so the page is no longer a single self-contained HTML
  file; ADR-009's collapsible template is dead code once this is `Active`.

## Verification

Human approval 2026-12-06; checks run 2026-12-06.

- [x] `make docs` → exits 0; `docs/index.html` title is the notebook title;
  `docs/cli.html` and `docs/reference/*.html` (14 pages) exist. (15 html under
  cli+reference, title matched)
- [x] `grep -c "code-fold" docs/index.html` → ≥ 30 (31 on 2026-12-06).
- [x] `git status` after `make docs` → no new untracked files outside `docs/`
  (`/index.ipynb`, `/objects.json`, `/reference/` are gitignored).

## Amendment of ADR-009 (explicit)

ADR-009 (`Active`) stated `docs/index.html` is produced by nbconvert with the
`collapsible` template from `notebooks/templates/`. This ADR **supersedes that
rendering step**: the page is rendered by Quarto, and the collapsible behaviour
is Quarto's `code-fold`. The template directory was deleted on ADR-013
activation (2026-12-06).

As amended on 2026-12-09, the supersession goes further than rendering: the
notebook is **no longer the published homepage** (see the Amendment at the top),
so ADR-009's "the notebook is the project page" clause is void. What still binds
the notebooks is their internal discipline — `.py` as source of truth, execution
only in `page-run`, kernel discovery via `MASCS_DSK` → cloned ESA tree → cluster
copy, run B skipped visibly rather than silently substituted. ADR-009's status
stays `Active`, amended by both this ADR and its own 2026-12-09 amendment.

## Waiver

None.
