"""Field registry and selective evaluation (ADR-003).

Every output column is registered against the SPICE primitives it needs. A
requested field set resolves to the transitive closure of only those
primitives, so ``--fields local_time`` runs ``sincpt``, ``recgeo`` and
``et2lst`` — three of the six calls — and never touches ``illumf``, ``subpnt``
or ``subslr``. On the full archive that is the difference between an afternoon
and a week.

The registry is declarative: primitives are the SPICE calls, fields are the
columns users ask for. ``plan_fields()`` resolves and validates a field set at
planning time; ``evaluate_fields()`` executes the plan, calling each primitive
once per sample regardless of how many requested fields share it.
"""
from __future__ import annotations

from dataclasses import dataclass, field as dc_field
from typing import Callable, Iterable

import numpy as np
import spiceypy

__all__ = ['Primitive', 'Field', 'PRIMITIVES', 'FIELDS', 'FieldPlan',
           'register_primitive', 'register_field', 'plan_fields',
           'plan_primitives', 'available_fields', 'evaluate_fields']


@dataclass(frozen=True)
class Primitive:
    """One SPICE call: what it depends on and which columns it produces."""
    name: str
    deps: tuple[str, ...]
    columns: tuple[str, ...]
    call: Callable[[dict], None]   # fills the context dict in place


@dataclass(frozen=True)
class Field:
    """One user-facing output column group, in terms of primitives."""
    name: str
    primitives: tuple[str, ...]
    columns: tuple[str, ...]


PRIMITIVES: dict[str, Primitive] = {}
FIELDS: dict[str, Field] = {}


def register_primitive(name: str, deps: Iterable[str], columns: Iterable[str],
                       call: Callable[[dict], None]) -> None:
    if name != name.strip():
        raise ValueError(f'primitive name has surrounding whitespace: {name!r}')
    if name in PRIMITIVES:
        raise ValueError(f'primitive registered twice: {name!r}')
    for dep in deps:
        if dep not in PRIMITIVES:
            raise ValueError(f'primitive {name!r} depends on unknown {dep!r}')
    PRIMITIVES[name] = Primitive(name, tuple(deps), tuple(columns), call)


def register_field(name: str, primitives: Iterable[str],
                   columns: Iterable[str]) -> None:
    if name != name.strip():
        raise ValueError(f'field name has surrounding whitespace: {name!r}')
    if name in FIELDS:
        raise ValueError(f'field registered twice: {name!r}')
    prims = tuple(primitives)
    for p in prims:
        if p not in PRIMITIVES:
            raise ValueError(f'field {name!r} uses unknown primitive {p!r}')
    FIELDS[name] = Field(name, prims, tuple(columns))


# --------------------------------------------------------------------------
# The six primitives of the pre-0.2.0 monolithic intersection call (ADR-007 removed it):
# one SPICE call each.
# Each `call` receives the context dict, uses only keys its deps produced and
# adds its own columns. Degrees where the legacy dict carried degrees.
# --------------------------------------------------------------------------

def _call_sincpt(ctx: dict) -> None:
    spoint, trgepc, srfvec = spiceypy.sincpt(
        ctx['method'], ctx['target'], ctx['et'], ctx['target_frame'],
        ctx['aberration_correction'], ctx['observer'], ctx['sensor_frame'],
        ctx['vector'])
    ctx['spoint'] = spoint
    ctx['trgepc'] = trgepc
    ctx['srfvec'] = srfvec


def _call_recgeo(ctx: dict) -> None:
    re = float(ctx['radii'][0])
    flat = (re - float(ctx['radii'][2])) / re
    lon, lat, alt = spiceypy.recgeo(ctx['spoint'], re, flat)
    ctx['tarlon'] = float(np.degrees(lon))
    ctx['tarlat'] = float(np.degrees(lat))
    ctx['taralt'] = float(alt)
    ctx['tardis'] = float(spiceypy.vnorm(ctx['srfvec']))
    # angular diameter of the target as seen from the spacecraft (pure math,
    # kept here so it costs no extra SPICE call)
    ctx['tarang'] = float(np.degrees(
        2 * np.arctan(max(ctx['radii'])
                      / spiceypy.vnorm(np.asarray(ctx['spoint'])
                                       + np.asarray(ctx['srfvec'])))))


def _call_illumf(ctx: dict) -> None:
    (_, _, phase, incdnc, emissn, visiblef, iluminatedf) = spiceypy.illumf(
        ctx['method'], ctx['target'], 'SUN', ctx['et'], ctx['target_frame'],
        ctx['aberration_correction'], ctx['observer'], ctx['spoint'])
    ctx['phase'] = float(phase * spiceypy.dpr())
    ctx['incdnc'] = float(incdnc * spiceypy.dpr())
    ctx['emissn'] = float(emissn * spiceypy.dpr())
    ctx['visiblef'] = bool(visiblef)
    ctx['iluminatedf'] = bool(iluminatedf)


def _call_et2lst(ctx: dict) -> None:
    """Local solar time as decimal hours (0..24).

    et2lst's string ltime and its hr/mn/sc/ampm parts are dropped: the
    decimal hour is the only form that sorts, subtracts and plots without
    re-assembly (0.3 release; the parts were never useful downstream).
    """
    hr, mn, sc, _ltime, _ampm = spiceypy.et2lst(
        ctx['et'], ctx['tarid'], np.radians(ctx['tarlon']),
        'PLANETOCENTRIC', 80, 80)
    ctx['ltime'] = float(hr) + float(mn) / 60.0 + float(sc) / 3600.0


def _call_utc(ctx: dict) -> None:
    """Acquisition UTC of the row, ISO string, from the row's own ET.

    The row ET is the integration start, so this matches the label's
    SPECTRUM_UTC_TIME (which is also the start), not the SIS evaluation
    midpoint the other fields use. et2utc is pure LSK math: no extra
    kernel calls, which is why it rides along with ``geometry``.
    """
    ctx['utc_time'] = str(spiceypy.et2utc(
        ctx.get('et_start', ctx['et']), 'ISOC', 3))


def _call_subpnt(ctx: dict) -> None:
    spoint, _, _ = spiceypy.subpnt(
        f"INTERCEPT/{ctx['method']}", ctx['target'], ctx['et'],
        ctx['target_frame'], ctx['aberration_correction'], ctx['observer'])
    re = float(ctx['radii'][0])
    flat = (re - float(ctx['radii'][2])) / re
    lon, lat, alt = spiceypy.recgeo(spoint, re, flat)
    ctx['sublon'] = float(np.degrees(lon))
    ctx['sublat'] = float(np.degrees(lat))
    ctx['subalt'] = float(alt)


def _call_subslr(ctx: dict) -> None:
    spoint, _, _ = spiceypy.subslr(
        f"INTERCEPT/{ctx['method']}", ctx['target'], ctx['et'],
        ctx['target_frame'], ctx['aberration_correction'], ctx['observer'])
    re = float(ctx['radii'][0])
    flat = (re - float(ctx['radii'][2])) / re
    lon, lat, alt = spiceypy.recgeo(spoint, re, flat)
    ctx['sunlon'] = float(np.degrees(lon))
    ctx['sunlat'] = float(np.degrees(lat))
    ctx['sunalt'] = float(alt)


register_primitive('sincpt', (), ('spoint', 'trgepc', 'srfvec'), _call_sincpt)
register_primitive('recgeo', ('sincpt',),
                   ('tarlon', 'tarlat', 'taralt', 'tardis', 'tarang'),
                   _call_recgeo)
register_primitive('illumf', ('sincpt',),
                   ('phase', 'incdnc', 'emissn', 'visiblef', 'iluminatedf'),
                   _call_illumf)
register_primitive('et2lst', ('recgeo',), ('ltime',), _call_et2lst)
register_primitive('subpnt', (), ('sublon', 'sublat', 'subalt'), _call_subpnt)
register_primitive('subslr', (), ('sunlon', 'sunlat', 'sunalt'), _call_subslr)
register_primitive('utc', (), ('utc_time',), _call_utc)


def _call_footprint(ctx: dict) -> None:
    """The SIS footprint diagnostics of one integration.

    Wraps :func:`msgmascsgeo.spicefuncs.sis_footprint` (the delivered CDR
    construction: swept smear + instantaneous iFOV, SIS sec 5.4.3 / fig 4)
    and carries the columns the delivered DDR names ALONG_TRACK_FOOTPRINT_SIZE
    (sweep), ACROSS_TRACK_FOOTPRINT_SIZE (width) and FOOTPRINT_AZIMUTH (axis).
    Needs int_time, the fov ring and the boresight on the context; the row
    dict carries them (cli.py puts them there; run() documents them).
    """
    from .spicefuncs import sis_footprint
    from .pipeline import fov_ring_cached
    ctx['fov_ring'] = fov_ring_cached()
    pts = sis_footprint(
        ctx['et'], ctx['int_time'], ctx['boresight'],
        ctx['method'], ctx['target'], ctx['target_frame'],
        ctx['aberration_correction'], ctx['observer'], ctx['sensor_frame'],
        ctx['radii'], ctx['tarid'], ctx['fov_ring'])
    ctx['footprint_centre'] = pts['centre']
    ctx['footprint_corners'] = [pts['c1'], pts['c2'], pts['c3'], pts['c4']]
    ctx['along_track_size'] = float(pts['sweep_km'])
    ctx['across_track_size'] = float(pts['width_km'])
    ctx['footprint_azimuth'] = float(pts['axis_az_deg'])


register_primitive('footprint', ('sincpt', 'recgeo'),
                   ('footprint_centre', 'footprint_corners',
                    'along_track_size', 'across_track_size',
                    'footprint_azimuth'),
                   _call_footprint)


def _call_fov_polygon(ctx: dict) -> None:
    """The modelled field of view: the iFOV swept over the integration.

    The project's purpose (00_PHILOSOPHY.md): what the instrument actually
    illuminated, not the five-point lossy description of it. The circular
    iFOV ring is intersected with the surface at the start and at the end
    of the integration (rays striding the cached ring, as the notebooks'
    ``swept_hull`` does); the convex hull of the two rings on the tangent
    plane at the midpoint intercept is the stadium the SIS construction
    measures with ``sweep_km``/``width_km``. Returned as an (n, 2) lon/lat
    ring (degrees), NOT antimeridian-split — the output layer owns that,
    so the raw geometry stays in one convention.

    Costs 2 x n_rays ``sincpt`` calls per row: the expensive field, and
    why it is a separate opt-in group rather than part of ``footprint``.
    """
    import shapely.geometry
    from . import fields
    from .pipeline import fov_ring_cached

    R = float(ctx['radii'][0])
    full_ring = fov_ring_cached()
    n_rays = max(ctx.get('fov_rays', 60), 8)
    ring = full_ring[::max(len(full_ring) // n_rays, 1)]

    ring_plan = fields.plan_primitives(('sincpt', 'recgeo'))

    def _ring_at(et):
        pts = []
        for v in ring:
            try:
                p = fields.evaluate_fields(
                    ring_plan, et=et, method=ctx['method'],
                    target=ctx['target'], target_frame=ctx['target_frame'],
                    aberration_correction=ctx['aberration_correction'],
                    observer=ctx['observer'], sensor_frame=ctx['sensor_frame'],
                    radii=ctx['radii'], tarid=ctx['tarid'], vector=v)
            except spiceypy.utils.exceptions.NotFoundError:
                continue                     # limb ray: hull what hit
            if np.isfinite(p['tarlon']):
                pts.append((p['tarlon'], p['tarlat']))
        return np.array(pts).reshape(-1, 2)     # empty ring stays (0, 2)

    et0 = ctx['et'] - (ctx['int_time'] or 0.0) / 2     # ctx et is the midpoint
    ring0 = _ring_at(et0)
    ring1 = _ring_at(et0 + (ctx['int_time'] or 0.0))
    rings = np.vstack([ring0, ring1])
    if len(rings) < 3:          # the fov never touches the surface: no polygon
        ctx['fov_polygon'] = None
        ctx['fov_ring_start'] = None
        ctx['fov_ring_end'] = None
        return

    # hull on the plane tangent to the sphere at the ring centroid, back to
    # lon/lat for storage. The projection is 3-D (orthonormal basis at the
    # centroid), NOT the equirectangular dlon*cos(lat0) shortcut: near the
    # poles the ring encircles the pole in longitude, cos(lat0) -> 0 and the
    # shortcut collapses the hull, then explodes it on unprojection.
    def _unit(lonlat):
        lon, lat = np.radians(lonlat[:, 0]), np.radians(lonlat[:, 1])
        return np.column_stack([np.cos(lat) * np.cos(lon),
                                np.cos(lat) * np.sin(lon),
                                np.sin(lat)])

    # centroid as the mean of unit vectors (a mean of wrapped lon/lat is
    # meaningless near the pole), tangent basis at that point
    c = _unit(rings).mean(axis=0)
    c = c / np.linalg.norm(c)
    ref = np.array([0.0, 0.0, 1.0]) if abs(c[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(ref, c)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(c, e1)

    def _plane(xy):
        v = _unit(xy)
        return np.column_stack([v @ e1, v @ e2]) * R

    def _unplane(p):
        v = c + (p[0] / R) * e1 + (p[1] / R) * e2
        v /= np.linalg.norm(v)
        return (float(np.degrees(np.arctan2(v[1], v[0]))),
                float(np.degrees(np.arcsin(np.clip(v[2], -1.0, 1.0)))))

    flat = _plane(rings)
    hull = shapely.geometry.MultiPoint(flat).convex_hull
    if hull.geom_type == 'Polygon':
        ctx['fov_polygon'] = np.asarray([_unplane(c) for c in hull.exterior.coords])
    else:                       # degenerate (single ray or collinear): the
        coords = np.asarray(hull.coords)    # ring itself is the extent
        ctx['fov_polygon'] = np.asarray([_unplane(c) for c in coords])
    ctx['fov_ring_start'] = ring0
    ctx['fov_ring_end'] = ring1


register_primitive('fov_polygon', ('sincpt', 'recgeo'),
                   ('fov_polygon',),
                   _call_fov_polygon)

# --------------------------------------------------------------------------
# Fields: what a user asks for, in terms of primitives.
# --------------------------------------------------------------------------

register_field('geometry', ('sincpt', 'recgeo', 'utc'),
               ('spoint', 'trgepc', 'srfvec', 'tarlon', 'tarlat', 'taralt',
                'tardis', 'tarang', 'utc_time'))
register_field('illumination', ('illumf',),
               ('phase', 'incdnc', 'emissn', 'visiblef', 'iluminatedf'))
register_field('local_time', ('et2lst',), ('ltime',))
register_field('subobserver', ('subpnt',), ('sublon', 'sublat', 'subalt'))
register_field('subsolar', ('subslr',), ('sunlon', 'sunlat', 'sunalt'))
register_field('footprint', ('footprint',),
               ('footprint_centre', 'footprint_corners',
                'along_track_size', 'across_track_size', 'footprint_azimuth'))
register_field('fov', ('fov_polygon',), ('fov_polygon',))


@dataclass(frozen=True)
class FieldPlan:
    """A resolved field set: which primitives run, in which order, and which
    columns come out. The output layer (ADR-006) derives its schema from
    ``columns``."""
    fields: tuple[str, ...]
    primitives: tuple[str, ...]     # execution order, deps first
    columns: tuple[str, ...]


def available_fields() -> tuple[str, ...]:
    return tuple(sorted(FIELDS))


#: pre-0.2.1 names accepted for compatibility (ADR-003 used them before the
#: field registry settled): 'subpoints' was the subobserver point group,
#: 'fov' the footprint construction (which compute runs separately from the
#: field plan, on sis_footprint, so it maps to nothing here and is dropped
#: with a note rather than an error).
FIELD_ALIASES = {'subpoints': 'subobserver'}


def plan_fields(requested: Iterable[str]) -> FieldPlan:
    """Resolve a field set to the minimal primitive set that produces it.

    Raises ValueError on an unknown or whitespace-damaged name, listing the
    available names — a planning-time failure, never a missing column later.
    Pre-0.2.1 aliases (``FIELD_ALIASES``) resolve to their current names.
    """
    requested = tuple(FIELD_ALIASES.get(f, f) for f in requested)
    if not requested:
        raise ValueError('no fields requested; available: '
                         + ', '.join(available_fields()))
    dirty = [f for f in requested if f != f.strip()]
    if dirty:
        raise ValueError(f'field name(s) with surrounding whitespace: {dirty}; '
                         'available: ' + ', '.join(available_fields()))
    unknown = [f for f in requested if f not in FIELDS]
    if unknown:
        raise ValueError(f'unknown field(s): {unknown}; available: '
                         + ', '.join(available_fields()))

    # transitive closure over primitive deps, then a stable topological order
    return _plan_from_primitives(
        [p for f in requested for p in FIELDS[f].primitives], requested)


def plan_primitives(names: Iterable[str]) -> FieldPlan:
    """A plan built from primitives directly, bypassing the field groups.

    Internal: the FOV ring sweep needs one surface intercept per ray and
    nothing else. Planning a user-facing group for it would drag in that
    group's other primitives once per ray (an ``et2utc`` per ray, twice
    over, is pure waste), and the ring only reads ``tarlon``/``tarlat``.
    """
    names = tuple(names)
    unknown = [n for n in names if n not in PRIMITIVES]
    if unknown:
        raise ValueError(f'unknown primitive(s): {unknown}; available: '
                         + ', '.join(sorted(PRIMITIVES)))
    return _plan_from_primitives(names, tuple(f'primitive:{n}'
                                              for n in names))


def _plan_from_primitives(names: Iterable[str],
                          requested: tuple[str, ...]) -> FieldPlan:
    # transitive closure over primitive deps, then a stable topological order
    chosen: dict[str, Primitive] = {}
    for name in names:
        _collect_primitive(name, chosen)
    ordered: list[str] = []
    for name in chosen:                    # dict order == registration order,
        _place(name, chosen, ordered)      # which already lists deps first
    columns: list[str] = []
    for p in ordered:
        columns.extend(chosen[p].columns)
    return FieldPlan(requested, tuple(ordered), tuple(columns))


def _collect_primitive(name: str, chosen: dict[str, Primitive]) -> None:
    if name in chosen:
        return
    p = PRIMITIVES[name]
    for dep in p.deps:
        _collect_primitive(dep, chosen)
    chosen[name] = p


def _place(name: str, chosen: dict[str, Primitive], ordered: list[str]) -> None:
    if name in ordered:
        return
    for dep in chosen[name].deps:
        _place(dep, chosen, ordered)
    ordered.append(name)


def evaluate_fields(plan: FieldPlan, *, et: float, method: str, target: str,
                    target_frame: str, aberration_correction: str,
                    observer: str, sensor_frame: str, radii,
                    tarid: int, vector, pid: int = 0) -> dict:
    """Run one plan for one sample, calling each planned primitive exactly once.

    Primitives are looked up from ``PRIMITIVES`` at call time, so tests can
    substitute fakes and count calls without kernels.
    """
    ctx = {'et': et, 'pid': pid, 'method': method, 'target': target,
           'target_frame': target_frame,
           'aberration_correction': aberration_correction,
           'observer': observer, 'sensor_frame': sensor_frame,
           'radii': radii, 'tarid': tarid, 'vector': vector}
    for name in plan.primitives:
        PRIMITIVES[name].call(ctx)
    out = {c: ctx[c] for c in plan.columns}
    out['et'] = et
    out['pid'] = pid
    out['method'] = method
    return out
