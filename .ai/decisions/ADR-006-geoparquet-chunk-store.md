# ADR-006: GeoParquet chunk store with a merged dataset and duckdb access
- **Status:** Active
- **Date:** 2026-12-04
- **Scope:** `msgmascsgeo/output.py`
- **Author:** Lean SDD session 2026-12-04

## Context
The notebook writes `csv.zip`, `geojson` and shapefiles by hand, always the full column set,
and must read everything back to look at anything. The MERTIS reference writes one GeoParquet
per chunk, merges with `pyarrow.dataset`, and queries in place with duckdb — including
`SELECT` of a column subset without loading the geometries.

The requirement this answers: write only the requested fields (ADR-003), and read back, for
example, just `pid`, `utc` and local time without paying for the iFOV polygons.

## Decision
GeoParquet is the only canonical store. Chunks are the unit of writing; a merged dataset is a
derived artifact, never the source.

- One parquet file per computed chunk, written by the worker or by a collector, into an output
  directory that is itself a `pyarrow.dataset`.
- `merge_chunks()` produces a compacted dataset alongside the chunks. Chunks are kept; merging
  is not a replacement and never deletes inputs.
- duckdb is the read/query interface. csv, geojson and other exports are duckdb `COPY TO`
  statements, not first-class writers in the package.
- The written schema is derived from the resolved field registry, so a partial run writes only
  the columns it computed.

## Resulting Specification
- Every dataset MUST carry provenance metadata in the parquet schema: git commit, config
  serialisation (metakernel, surface method, sensor, aberration correction), field list,
  `spiceypy` version, and package version.
- A dataset written with the `ELLIPSOID` surface method MUST record it in provenance
  (ADR-004), and reading it back MUST surface that fact.
- Chunk filenames MUST encode the `pid` range they cover so a reader can skip irrelevant files.
- `merge_chunks()` MUST be idempotent and MUST NOT modify or delete chunk files.
- Reading a subset of columns MUST NOT deserialise the geometry column (parquet column
  projection); a test MUST assert this.
- The FOV/iFOV geometry MUST be stored in a single geometry column with a declared CRS
  (planetocentric east longitude, EPSG not earth-bound; recorded in metadata), not as
  separate lat/lon pairs pretending to be planar.
- Re-running a chunk MUST overwrite that chunk file and MUST NOT create duplicates in the
  merged dataset.

## Alternatives Considered
- csv/geojson as today: rejected — no column projection, no types, and the iFOV polygons make
  the files enormous.
- SQLite/PostGIS as the store: rejected for now — good for joins across products, but the
  workflow here is write-once-scan-many, and duckdb over parquet needs no server or schema
  migration. Revisit if products need to be joined with the existing MASCS Postgres work.
- csv/geojson as first-class writers: rejected — duplicates duckdb's `COPY TO` and invites
  schema drift between formats.

## Consequences
- Positive: selective reads make the local-time-only and geometry-only use cases cheap; the
  merged file is regenerable; provenance travels with the data.
- Negative: parquet is not human-inspectable; debugging wants a `--preview` csv export path.
- Negative: a planetocentric CRS in a GeoParquet file has no clean EPSG code for Mercury, so
  consumers must read the metadata rather than assume earth datums.

## Verification

Human approval 2026-12-07 (all six flips together). All Verification checks
executed: kernel-free at implementation, Tier-2 on the cluster 2026-12-07
(see the index row and 03_CURRENT_STATUS for what the run fixed).
- [x] `python -m pytest tests/test_output.py -q` → 6 passed -q -k output_roundtrip` → passes; write then read returns identical values and dtypes
- [ ] `python -m pytest tests -q -k column_projection` → passes; reading `['pid','ltime']` does not touch the geometry column (asserted via a pyarrow read callback)
- [ ] `python -m pytest tests -q -k provenance` → passes; metadata records commit, config and field list
- [ ] `python -m pytest tests -q -k merge_idempotent` → passes; running `merge_chunks()` twice yields the same row count
- [ ] `manual:` `duckdb -c "SELECT count(*) FROM 'out/*.parquet'"` on a real run → matches the measurement count

## Waiver
None.
