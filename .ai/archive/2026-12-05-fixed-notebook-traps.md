# Fixed traps moved out of `03_CURRENT_STATUS.md` — 2026-12-05

History lives in git; this is only what was in the live status file and is no longer
actionable. `archive/` is outside the agent read path.

## Trap: `spiceypy.getfov()` return order (FIXED 2026-12-04)
`spiceypy.getfov()` returns `(shape, frame_name, bsight, frame_id, vectors)` in
spiceypy 8; the notebooks unpacked it as `(shape, sensor_frame, bsight, vectors, bounds)`.
Index 1 is the frame *name*, not the id; it worked only because `pxform` accepts a name.
Fixed 2026-12-04 in both notebooks; ADR-004 must still pin this down when the FOV read
moves into the package.

## Trap: `notebooks/SPICE_MASCS.py` SPARE columns and metakernel glob (FIXED 2026-12-04, superseded 2026-12-05)
Dropped `SPARE_1..SPARE_5` by name (KeyError on granules without `SPARE_1`) and globbed
`*tm` for the metakernel. Fixed 2026-12-04 by dropping columns by prefix and loading one
explicit DSK-free metakernel (`/lro3/mess_damo/messsp_1000/extras/mk_local/msgr_2011_v10.tm`).
Superseded 2026-12-05: that hard-coded cluster path is gone — the notebook now resolves the
load plan with `msgmascsgeo.kernels.build_specs` and discovers the terrain model
(ADR-009). `read_pds()` (ADR-004) must keep the prefix-drop behaviour.

## Debt: `notebooks/SPICE_MASCS.py` carried the old manual kernel setup (closed 2026-12-05)
The `/tmp/spice_kernels_messenger` symlink cell and the bundled NAIF metakernel (which needs
the unfetchable m002 DSK) sat alongside a working explicit metakernel path. Closed: the
symlink is now the documented short-path mechanism that `msgmascsgeo.kernels` requires, the
metakernel is resolved from the repo copy with missing entries dropped into a derived copy,
and no host path remains in the notebook.
