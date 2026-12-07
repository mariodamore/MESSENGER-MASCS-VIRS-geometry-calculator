# ADR-002: Two-tier verification harness, golden reference before any refactor
- **Status:** Active
- **Date:** 2026-12-04
- **Scope:** `tests/*`, `msgmascsgeo/*`
- **Author:** Lean SDD session 2026-12-04

## Context
The only check in the repo is `test_environment.py`, which asserts the Python major version.
The science output is validated by running `notebooks/SPICE_MASCS.ipynb` by hand. The planned
refactor (ADR-003 to ADR-007) rewrites every code path that produces a number, so there needs
to be a way to prove the refactor preserves behaviour — and a way to detect when it
deliberately does not, which is the point of the geometry calibration work.

A constraint on the harness: the SPICE kernels are not in the repo (ADR constraint: never
commit kernels). On the current machine `data/raw/spice_kernels/NASA/` holds only the download
scripts and the metakernel, so any check requiring real kernels cannot run in CI or on a fresh
clone.

## Decision
Two tiers.

- **Tier 1 — kernel-free.** Tests that run anywhere, with no SPICE kernels and no network.
  **Amended 2026-12-06:** implemented not against a stub `spiceypy` but against the real
  kernel-free code paths — the PDS3 reader and CLI verbs (ADR-012), the kernel plan/derived
  metakernel logic (ADR-008, with metakernel parsing skipped when planetary_coverage is
  absent) and download against a local HTTP mirror. A stub-spiceypy tier returns with
  ADR-003/004, when the field planner and config validation exist to test.
- **Tier 2 — golden reference.** A frozen output captured from the *current* code on the
  bundled test CDR (`data/raw/test/.../virsvd_orb_11224_214005.lbl`), replayed and compared
  numerically. Requires the NASA SPICE subset and the ESA DSK tree; skips with an explicit
  message when they are absent, never silently passes.

The golden capture happens **before** the refactor, from the code as it stands at the tag the
baseline is taken at, so it pins today's behaviour including its flaws.

## Resulting Specification
- `tests/` MUST exist and `python -m pytest tests -q` MUST pass on a machine with no SPICE
  kernels, with Tier-2 tests reporting `skipped: kernels not installed`, not `passed`.
- The golden fixture MUST record: the git commit of the code that produced it, the metakernel
  path, the DSK surface id, the `spiceypy` version, and the row count.
- Tier-2 comparison MUST be numeric with a stated tolerance per field, not string equality.
- A Tier-2 failure MUST name the field and the largest absolute delta, not just "mismatch".
- Deliberate divergence from the golden baseline (calibration changes) requires updating the
  fixture in the same commit, with the reason in the commit message.

## Alternatives Considered
- Snapshot the notebook outputs with `pytest-notebook`: rejected — couples verification to
  notebook execution order and still needs kernels.
- Skip verification, review by eye: rejected — the refactor touches every numeric path and the
  calibration work needs a reference to measure against.

## Consequences
- Positive: ADR-003..007 become safe to execute; the calibration phase gets a measurable target.
- Negative: the golden fixture is a binary-ish artifact in the repo and must be regenerated
  whenever the kernels change version. Tier-2 coverage is one orbit-day only.

## Verification

Human approval 2026-12-06. Tier-1 checks executed 2026-12-06. **Tier-2 executed
2026-12-07 on the cluster volume** (mertis env, spiceypy 8.3.0/CSPICE N0067,
mercury_m005 DSK): `tests/test_golden.py` captures the fixture (421 rows of the
bundled granule, full field plan, DSK surface, provenance block with commit,
metakernel, DSK, spiceypy version, row count) and replays it. Note: the fixture
pins the 0.2.0 API, not the pre-refactor 0.1.0 behaviour — the refactor landed
before the capture, so it is a forward regression baseline, not a
refactor-equivalence proof.

- [x] `make test` (`pytest tests/ -q -m "not download"`) → exit 0, 32 passed on a machine
      path with no kernel requirement (2026-12-06); `make test-download` adds the 5
      network tests
- [x] `python -m pytest tests -q -k golden` (kernels installed) → exit 0, all fields
      within tolerance (2026-12-07, 4 passed)
- [x] `python -m pytest tests -q -k golden` after perturbing one field by 1e-3 → exit 1,
      names the field — executed as `test_golden_compare_names_field_and_delta`
      (2026-12-07): the comparator reports tarlon, delta 1e-3
- [x] `manual:` `MASCS_KERNEL_ROOT=/nonexistent pytest tests/ -m "not download"` →
      82 passed, 2 skipped with "kernel tree not found at /nonexistent (set
      MASCS_KERNEL_ROOT)", exit 0 (2026-12-07)

## Waiver
None.
