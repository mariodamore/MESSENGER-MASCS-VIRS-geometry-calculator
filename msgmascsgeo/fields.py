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
           'available_fields', 'evaluate_fields']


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
    hr, mn, sc, ltime, ampm = spiceypy.et2lst(
        ctx['et'], ctx['tarid'], np.radians(ctx['tarlon']),
        'PLANETOCENTRIC', 80, 80)
    ctx['hr'] = int(hr)
    ctx['mn'] = int(mn)
    ctx['sc'] = float(sc)
    ctx['ltime'] = float(ltime)
    ctx['ampm'] = str(ampm)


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
register_primitive('et2lst', ('recgeo',),
                   ('hr', 'mn', 'sc', 'ltime', 'ampm'), _call_et2lst)
register_primitive('subpnt', (), ('sublon', 'sublat', 'subalt'), _call_subpnt)
register_primitive('subslr', (), ('sunlon', 'sunlat', 'sunalt'), _call_subslr)

# --------------------------------------------------------------------------
# Fields: what a user asks for, in terms of primitives.
# --------------------------------------------------------------------------

register_field('geometry', ('sincpt', 'recgeo'),
               ('spoint', 'trgepc', 'srfvec', 'tarlon', 'tarlat', 'taralt',
                'tardis', 'tarang'))
register_field('illumination', ('illumf',),
               ('phase', 'incdnc', 'emissn', 'visiblef', 'iluminatedf'))
register_field('local_time', ('et2lst',),
               ('hr', 'mn', 'sc', 'ltime', 'ampm'))
register_field('subobserver', ('subpnt',), ('sublon', 'sublat', 'subalt'))
register_field('subsolar', ('subslr',), ('sunlon', 'sunlat', 'sunalt'))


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


def plan_fields(requested: Iterable[str]) -> FieldPlan:
    """Resolve a field set to the minimal primitive set that produces it.

    Raises ValueError on an unknown or whitespace-damaged name, listing the
    available names — a planning-time failure, never a missing column later.
    """
    requested = tuple(requested)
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
    chosen: dict[str, Primitive] = {}
    for f in requested:
        for p in FIELDS[f].primitives:
            _collect_primitive(p, chosen)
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
