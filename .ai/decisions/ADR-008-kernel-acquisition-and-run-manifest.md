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
- **The metakernel is an input, not an artefact.** The tool reads it and never
  writes to it. A curated `.tm` — including one with a DSK line already in it,
  like the `mk_mod` copies on the cluster — is used exactly as it stands.
- **`--dsk FILE` is the only option that changes the kernel list.** It appends
  that file as the last `KERNELS_TO_LOAD` entry, replacing any DSK the
  metakernel already lists, and is the only case in which a derived copy is
  written. Omit it and the metakernel's own DSK entry, if any, is kept.
- **A derived metakernel is written only then**, beside the source as
  `<source>_with_dsk.tm` (`--derived-mk` to move it). It lists *all* entries with
  the concrete paths this run resolved, and carries a header naming its source,
  so it can never be mistaken for a curated file.
- **A different kernel root needs no rewritten file**: at load time
  `planetary_coverage.MetaKernel(mk, KERNELS=root)` substitutes `PATH_VALUES` in
  a temporary copy. `--kernels-dir` overrides the root for locating and fetching.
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
- A run that does not use `--dsk` MUST NOT write a metakernel at all.
- The derived metakernel MUST list every entry of the source with the DSK
  replaced, MUST use absolute paths only, and MUST load with a plain
  `spiceypy.furnsh` with no planetary_coverage substitution.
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
Executed 2026-12-04 on this machine with the `datascience` conda env; 45/45
automated checks pass (`fetch-kernels` driven as a subprocess against the shipped
metakernel and the real 917 MB kernel tree).

- [x] plain run: source `.tm` byte-identical afterwards, no derived file written,
      manifest reports `metakernel_modified: false` and the mk's own DSK entry kept
- [x] `--only 'ik/*'` → 13 kernels downloaded from NAIF; re-run → 0 downloaded,
      proving tree reuse; `--only` leaves the DSK selected
- [x] `--dsk FILE` → derived `.tm` written, source untouched, 18 absolute entries,
      the passed DSK last and alone, entry list identical on a second run
- [x] `spiceypy.furnsh` on the derived file with the DSK line removed → 17 kernels
      load, `bodvrd('MERCURY','RADII')` and `getfov(MSGR_MASCS_VIRS)` → CIRCLE
- [x] every manifest field present: all 18 geometry parameters with defaults and
      sources, every CLI option including unset ones, git state, package versions
- [x] failures leave a manifest: missing `--dsk` file, missing metakernel,
      `--no-download` with gaps
- [x] `import msgmascsgeo.manifest` on an interpreter without planetary_coverage
- [ ] `--dsk` with the real ESA terrain model, and `sincpt` reproducing the
      notebook geometry. **Unverified here**: the DSK is not on this machine.
      It is on the cluster at `/lro3/mess_damo/messsp_1000/extras/`.

## Waiver
None.
