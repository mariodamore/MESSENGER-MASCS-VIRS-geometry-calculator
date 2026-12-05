# Decision Index

> Agents act on this table (Tier 1) and **do not open ADR files** unless a summary is not
> enough (e.g. a waiver in force) or you are implementing an ADR's behavior. ADRs are human
> deep-dives. Keep one row per decision; archive superseded rows.

| ADR | Title | Status | Scope | Date | Summary (what + key consequence) |
|---|---|---|---|---|---|
| ADR-001 | Two-layer geometry strategy | Proposed | `msgmascsgeo/*` | 2026-12-04 | spiceypy owns every number in a product; `planetary_coverage` is an optional `[coverage]` extra for planning plots only and must never be imported by the compute path. |
| ADR-002 | Two-tier verification harness | Proposed | `tests/*` | 2026-12-04 | Kernel-free logic tests plus a golden reference from today's code on the bundled granule; Tier 2 skips loudly when kernels are absent. Must land before the refactor. |
| ADR-003 | Field registry, selective evaluation | Proposed | `msgmascsgeo/fields.py`, `msgmascsgeo/geometry.py` | 2026-12-04 | Requested fields resolve to the minimal SPICE primitive set: `local_time` runs 3 of 6 calls, `geometry` runs 2. Output columns derive from the registry, not a hardcoded list. |
| ADR-004 | Typed config and PDS input contract | Proposed | `msgmascsgeo/config.py`, `msgmascsgeo/input.py` | 2026-12-04 | Frozen `GeometryConfig` replaces nine positional args; `read_pds()` yields `pid`/`et`/`fov_vectors`/`int_time`. Surface method is an enum defaulting to DSK; ELLIPSOID warns and is recorded in provenance. |
| ADR-005 | Pluggable chunked execution | Proposed | `msgmascsgeo/executors.py`, `msgmascsgeo/pipeline.py` | 2026-12-04 | `serial`/`process`/`dask` behind one switch, ProcessPoolExecutor default. SPICE state is process-global, so: spawn start method, kernels loaded per worker, one thread per process, deterministic pid-range chunks. |
| ADR-006 | GeoParquet chunk store | Proposed | `msgmascsgeo/output.py` | 2026-12-04 | One parquet per chunk as a pyarrow dataset, optional idempotent merge, duckdb for queries and csv/geojson export. Column projection must let you read local time without touching geometries. |
| ADR-007 | Break the 0.1.0 API, release 0.2.0 | Proposed | `msgmascsgeo/*`, `notebooks/*` | 2026-12-04 | No compatibility shims: delete `geometry_intersect` and `row_to_shape`, migrate the notebook in the same commit. 0.1.0 stays citable via git tags. Takes the two latent bugs with it. |
| ADR-008 | Kernel acquisition tool and run manifest | Proposed | `msgmascsgeo/kernels.py`, `msgmascsgeo/cli.py`, `msgmascsgeo/manifest.py` | 2026-12-04 | `msgmascsgeo fetch-kernels` replaces both shell scripts: `--kernels-dir` to choose or reuse a tree, the metakernel is an input that is never modified, `--dsk FILE` is the only thing that writes a derived copy, auto short symlink because SPICE truncates kernel paths at 80 characters, and a JSON manifest of every parameter including defaults. Implemented, 45/45 checks pass. |
| ADR-009 | The example notebook is the published project page | Active | `notebooks/*`, `docs/*`, `Makefile` | 2026-12-05 | `make page` (= `page-sync` jupytext → `page-run` execute → `page-html` render, so the page re-renders without kernels) publishes `docs/index.html` with Jekyll disabled and code cells collapsed by a `collapsible` nbconvert template (inline CSS/JS, no dependency). The notebook runs one footprint construction twice (ELLIPSOID = reproduction, DSK = the update), discovers the terrain model via `MASCS_DSK` → cloned ESA tree → cluster, and skips run B visibly instead of substituting the ellipsoid; it also overlays the swept iFOV on the diamond (the five-point footprint covers 58% of it). Scoped waiver for the ellipsoid-as-reproduction-baseline. Human-approved and verified 2026-12-05: both runs execute on the cluster volume (centre shift mean 0.286 km, max 1.63 km). **Flag:** its grep-based ADR-007 check now also hits `spicefuncs.sis_footprint`. |
| ADR-010 | Basemap context for the example figures, as committed cutouts | Proposed | `scripts/*`, `data/processed/*`, `notebooks/*` | 2026-12-05 | `scripts/cut_basemap.py` cuts four windows of the 166 m MDIS mosaic into `data/processed/mdis_basemap/` and those 537 KB cutouts ARE committed with provenance (basename only) and a credit; the 4.3 GB mosaic stays outside the repo, named by `--cog`/`$MASCS_BASMAP`, never hard-coded. The notebook reads tiles only and draws on a blank background with a printed warning when they are missing. Zoom windows at native 166 m, track window decimated. Deliberately a script, not `msgmascsgeo` code. Georeferencing checked against Vivaldi and Debussy. |

ADR-009 is `Active` (human-approved 2026-12-05). The other nine are `Proposed`:
agent-authored, ADR-001..008 on 2026-12-04 and ADR-010 on 2026-12-05. ADR-001..007 are
unverified
planning records; ADR-008 is already implemented with most of its verification
executed, and needs approval to become `Active`. Implementation order for the rest is
the numeric order; ADR-002 gates the rest.

Mining the pre-2026 code for decisions already made but never written down is available on
request (`leansdd-adr-mine`), recorded as `Proposed`.

_Last updated: 2026-12-05 @ f9e2a9b_
