# ADR-008: Kernel acquisition tool, derived metakernel, run manifest
- **Status:** Active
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
- **The metakernel is an input, not an artefact.** The tool reads it and never
  writes to it. A curated `.tm` — including one with a DSK line already in it,
  like the `mk_mod` copies on the cluster — is used exactly as it stands.
- **`--dsk FILE` is the only option that changes the kernel list.** It appends
  that file as the last `KERNELS_TO_LOAD` entry, replacing any DSK the
  metakernel already lists, and is the only case in which a derived copy is
  written. Omit it and the metakernel's own DSK entry, if any, is kept.
- **A derived metakernel is written when, and only when, what SPICE would load
  differs from what this run resolved.** Three things trigger it: `--dsk` changed
  the list, `--kernels-dir` is not the root `PATH_VALUES` names, or the paths had
  to be shortened. It goes beside the source as `<source>_derived.tm`
  (`--derived-mk` to move it), lists *all* entries with the concrete paths this
  run resolved, and carries a header naming its source, so it can never be
  mistaken for a curated file. If the run then fails, the copy is removed: a
  metakernel listing files that are not there is worse than none.
- **What the run reports is what you hand to `furnsh`.** `metakernel_used` is a
  file that loads on this machine; the source file, whose `PATH_VALUES` may point
  somewhere else entirely, is not necessarily loadable and is not what is reported.
- **Short paths are guaranteed automatically.** When a resolved path would exceed
  `SPICE_PATH_LIMIT = 80`, the tool creates a short symlink
  (`/tmp/msgmascsgeo_kernels`, `--symlink` to change, `--no-shorten` to disable)
  and resolves every entry inside the kernel root through it. A path outside the
  root that is still too long is an error, not a silent truncation.
- **Terrain models are never fetched from the NASA archive**, which does not
  carry them; a missing DSK is reported with the clone instruction and does not
  fail the run, while a kernel that *should* have downloaded still does.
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
- The tool MUST NOT modify the metakernel it is given, in any code path.
- A run whose root, path lengths and kernel list all match the source MUST NOT
  write a metakernel at all.
- `metakernel_used` MUST be a file that `spiceypy.furnsh` accepts on this
  machine, or the run MUST say why it does not (a kernel that exists nowhere).
- A derived metakernel written by a run that then fails MUST be removed.
- The derived metakernel MUST list every entry of the source, MUST use absolute
  paths only, and MUST load with a plain `spiceypy.furnsh` with no
  planetary_coverage substitution.
- A kernel root given on the command line MUST be used as written, not resolved
  to its target: a short symlink is how a path stays under the limit.
- No path written into a metakernel may exceed 80 characters; the tool MUST
  create a short link rather than emit a path over that limit, and MUST fail
  loudly on one it cannot shorten.
- `--only` filters what is *downloaded*; it MUST NOT drop entries from the
  metakernel or deselect the DSK.
- A missing kernel that the remote does not carry MUST be a warning with the
  clone instruction; a missing kernel the remote does carry MUST fail the run.
- The manifest MUST record which metakernel the run actually loads
  (`metakernel_used`) and whether it differs from the source
  (`metakernel_modified`).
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
- Positive: an existing curated tree — the cluster's `/lro3/mess_damo/messsp_1000/`
  with its `extras/` metakernels, DSK line included — is used as-is, with no
  symlink at all, since those paths stay under the limit.
- Negative: a symlink in `/tmp` is invisible state. It is recorded in the manifest
  and printed on every run, but a run on a machine with a cleared `/tmp` silently
  recreates it.
- Negative: `SPICE_PATH_LIMIT = 80` is empirical, from one toolkit version. A
  future CSPICE may raise it; the constant is named and commented for exactly
  that reason.

## Verification
Executed 2026-12-04 on this machine with the `datascience` conda env.
Two suites, both driving the installed CLI as a subprocess:
**34/34** on the kernel tool against the real 917 MB tree, and **43/43** on the
bundled granule, comparing against the values stored in `notebooks/SPICE_MASCS.ipynb`
(which were produced with the DSK terrain model loaded).

- [x] plain run: source `.tm` byte-identical afterwards; a derived copy is written
      because `PATH_VALUES` names `/tmp/spice_kernels_messenger`, and it loads
- [x] with that symlink present and passed as `--kernels-dir`, no copy is written
      at all and the source loads as it stands
- [x] `--dsk FILE` → the passed model is last and alone among 18 absolute entries;
      `furnsh` hands SPICE exactly that file; entry list identical on a second run
- [x] `--only 'ik/*'` → 13 kernels downloaded from NAIF, re-run downloads none;
      `--only` leaves the DSK selected and the metakernel full-length
- [x] a failed run (`--no-download` with gaps) leaves no derived metakernel behind
- [x] granule: 421 rows read; sensor/target ids, radii, FOV boundary vector and
      `utc2et` reproduce the notebook exactly
- [x] clocks: `scs2e` and `utc2et` agree to ~1 ms over all 421 rows once the CDR's
      1-second `SPECTRUM_UTC_TIME` resolution is accounted for (spread 1.0006 s,
      residual spread 0.0008 s, no drift)
- [x] geometry at pid 200: local time, subpoint, solar position and `trgenpc`
      identical to the notebook's DSK run; `tarlon` -0.0015 deg, surface point
      108 m away, incidence +0.41 deg — all ellipsoid-vs-terrain, as expected
- [x] `row_to_shape` over 3 rows: physical angles, valid local times, and
      incidence 30.49 vs the CDR's own 30.62, emission 48.27 vs 48.07
- [x] `--dsk` with the real ESA terrain model and `sincpt` on `DSK/UNPRIORITIZED`.
      (executed 2026-12-04 on the cluster volume: both notebook runs complete, DSK
      centre-shift mean 0.286 km; re-confirmed 2026-12-06)
      **Unverified here**: the model is on the cluster at `/lro3/mess_damo/messsp_1000/extras/`.

## Waiver
None.
