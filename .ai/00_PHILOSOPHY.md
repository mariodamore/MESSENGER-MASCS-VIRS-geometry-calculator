# Design Philosophy
Guidance, not rules. These evolve as the project matures.

## The modelled FOV is the point

The driving purpose of this repository is to produce the **full modelled
field of view** of each MASCS observation — not merely to reproduce the
archive's five-point representation of it.

The delivered DDR geometry gives, per spectrum, five points: the footprint
centre and four boundary points. For VIRS that diamond is a *lossy
description* of what the instrument actually illuminated: a 0.023 deg
circular iFOV dragged across the surface by the spacecraft motion over the
integration time. The five points capture the swept extent but lose the
shoulders — of the order of 60% of the true illuminated area at long
integrations. For UVVS the five points happen to be the complete story
(instantaneous slit rectangle), but only because that channel does not
scan; the reasoning had to be established, not assumed.

So the compute pipeline models what the instrument saw, from the SPICE
geometry, and the archive's five points become a *validation target*
rather than the product:

```
delivered five points   ->   validation of the model
modelled iFOV (ring of rays at t0 .. t0+T, unioned)
                        ->   THE product: the modelled FOV polygon
```

Everything else follows from that stance:

- **Reproduce first, then extend.** The SIS construction is implemented
  verbatim and validated against the delivered points before anything
  beyond it is computed. A model nobody has checked against the archive
  is a hypothesis, not a geometry.
- **The delivered geometry is an input, not an oracle.** Where model and
  archive disagree, the disagreement is measured, attributed (surface
  model, kernel version, partition, or archive defect) and recorded —
  not smoothed over.
- **Surface choice is part of the answer.** Ellipsoid reproduces the
  archive; the MLA terrain model (DSK) is the update. Both are computed
  and reported; which one is "the" geometry is a documented choice, not
  a hidden default.

Practical consequence for the output layers: a geometry product that
carries only the diamond (or only a point) under-serves the project's
purpose. The modelled swept-FOV polygon is a first-class output column
(`fov` field group, `fov_polygon` geometry in GeoParquet outputs — and the
*primary* geometry there, with the diamond and the centre point as
fallbacks), alongside — never instead of — the delivered-representation
columns needed for validation. Where the observation is off-nadir the
polygon shows what the diamond cannot: a foreshortened elliptical
illuminated patch, not a rectangle stretched along the sweep.

_Last updated: 2026-12-10 @ fov field group complete (sliver bug fixed,
primary geoparquet geometry, compute defaults to all groups)_
