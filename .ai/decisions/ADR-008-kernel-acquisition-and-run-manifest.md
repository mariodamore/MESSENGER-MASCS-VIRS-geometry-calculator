# ADR-008: Kernel acquisition tool, derived metakernel, run manifest
- **Status:** Proposed
- **Date:** 2026-12-04
- **Scope:** `msgmascsgeo/kernels.py`, `msgmascsgeo/cli.py`, `msgmascsgeo/manifest.py`, `pyproject.toml`
- **Author:** Lean SDD session 2026-12-04

## Context
Kernel setup was two shell scripts with no options: `wget -r` against a fixed URL
list, and a bare `git clone` for the ESA DSK. Neither could target a chosen
directory, reuse an existing tree, or produce a metakernel for a machine other
than the one they were written on. The shipped metakernel hardcodes
`PATH_VALUES = ( '/tmp/spice_kernels_messenger')`, so every new machine needed the
manual symlink dance in README steps 5-7.

**Measured constraint.** NAIF documents a 255-character limit on kernel file names,
but a text metakernel truncates each `KERNELS_TO_LOAD` element far earlier. On
CSPICE N0067 / spiceypy 8.0.2 a 78-character path loads and an 82-character path
fails with `SpiceNOSUCHFILE` naming a truncated path. `PATH_VALUES` itself fails
with `SpiceTYPEMISMATCH` past roughly 103 characters. This is the real reason the
`/tmp` symlink exists, and it is why "just use absolute paths" does not work: the
repo's own kernel paths are 159 characters.

The DSK terrain model is also not on the NASA archive, so a naive "download
everything in the metakernel" 404s on exactly the entry that matters most.

## Decision
One package command, `msgmascsgeo fetch-kernels`, replacing both scripts, plus a
manifest contract every run must satisfy.

- **Output directory is an argument.** `--kernels-dir` declares where the tree
  lives; an existing tree is reused, never re-downloaded.
- **The DSK is opt-in and explicit.** The source metakernel's DSK entry is always
  dropped. `--dsk FILE` appends exactly that file as the last `KERNELS_TO_LOAD`
  entry, and must exist locally — it cannot come from the NASA remote.
- **A derived metakernel is written, never the source edited.** It lists exactly
  the entries this run selected, with `PATH_VALUES` pointing at a usable root.
- **Short paths are guaranteed automatically.** When a resolved path would exceed
  `SPICE_PATH_LIMIT = 80`, the tool creates a short symlink
  (`/tmp/msgmascsgeo_kernels`, `--symlink` to change, `--no-shorten` to disable)
  and writes the metakernel against it. Kernels still live where the user asked.
- **`planetary_coverage` does the parsing and downloading**, as an optional
  `[kernels]` extra, consistent with ADR-001. It is imported lazily so the
  compute path never needs it.
- **Every run writes a JSON manifest** containing every CLI option including
  defaults, the resolved kernel list with sizes, the path strategy, git state,
  package versions, and the full geometry parameter table with defaults
  (`msgmascsgeo show-defaults` prints that table on its own).

## Resulting Specification
- `msgmascsgeo fetch-kernels` MUST accept `--kernels-dir`, `--dsk`, `--only`,
  `--remote`, `--dry-run`, `--no-download`, `--symlink` and `--manifest`.
- A run MUST leave a manifest even when it fails, recording why.
- The derived metakernel MUST list only the selected entries and MUST load with a
  plain `spiceypy.furnsh` with no planetary_coverage substitution.
- No path written into the derived metakernel may exceed 80 characters; the tool
  MUST create a short link rather than emit a path over that limit.
- Omitting `--dsk` MUST produce a metakernel with no terrain model AND a manifest
  note saying the resulting geometry is the ellipsoid approximation.
- `msgmascsgeo` and `msgmascsgeo.manifest` MUST import without
  `planetary_coverage` installed.

## Alternatives Considered
- Keep the shell scripts, add flags: rejected — no way to reuse the KPL parser,
  no manifest, and nothing importable from the pipeline later.
- Absolute paths in `KERNELS_TO_LOAD`, no symlink: rejected — measured to fail at
  82 characters, and this repo's paths are 159.
- Vendor a stdlib downloader to avoid the dependency: rejected for now — the
  optional extra costs the compute path nothing and their KPL parser is better
  tested than anything I would write.

## Consequences
- Positive: README steps 5-7 collapse to one command; a kernel tree on the server
  can be pointed at instead of re-downloaded; the partial `--only` mode makes
  kernel-dependent work cheap to start.
- Positive: the 80-character trap is now enforced by code instead of folklore.
- Negative: a symlink in `/tmp` is invisible state. It is recorded in the manifest
  and printed on every run, but a run on a machine with a cleared `/tmp` silently
  recreates it.
- Negative: `SPICE_PATH_LIMIT = 80` is empirical, from one toolkit version. A
  future CSPICE may raise it; the constant is named and commented for exactly
  that reason.

## Verification
Executed 2026-12-04 on this machine with the `datascience` conda env.
- [x] `msgmascsgeo fetch-kernels --dry-run` → 17 entries, DSK entry absent, 0 written
- [x] `msgmascsgeo fetch-kernels --only 'lsk/*' ... --only 'ik/*'` → 13 kernels
      downloaded from NAIF, exit 0
- [x] re-run the same command → `13 present, 0 downloaded`, proving tree reuse
- [x] `spiceypy.furnsh(derived_metakernel)` → 14 kernels loaded; `utc2et`,
      `bodvrd('MERCURY','RADII')`, `sce2s`/`scs2e` round-trip (delta 3e-7 s),
      `getfov('MSGR_MASCS_VIRS')` → CIRCLE / `MSGR_MASCS_VIRS`, and
      `pxform('J2000','IAU_MERCURY')` all succeed
- [x] `python -c "import msgmascsgeo.manifest"` on an interpreter without
      planetary_coverage → succeeds
- [ ] `msgmascsgeo fetch-kernels` with no `--only` → full subset loads and
      `sincpt` reproduces the notebook geometry. **Unverified**: needs the SPK/CK
      files, several hundred MB, not fetched here.
- [ ] `--dsk` with a real ESA DSK file → unverified, the ESA tree is not cloned here.

## Waiver
None.
