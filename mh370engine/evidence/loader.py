"""Evidence registry loader: schema validation, depends_on resolution, double-counting refusal, mode overrides.

    from mh370engine.evidence import load_registry, load_observations
    reg = load_registry(overrides={'VIIRS-185537': 'prob', 'group:coverage': 'off'})
    obs = reg.observations                      # list[api.Observation]

Overrides (applied in this order, later wins): '*' -> 'kind:<kind>' -> 'group:<group>' -> '<id>'. A value is a mode
string ('hard'|'prob'|'diag'|'off') or a dict with any of mode, sigma, tol_sigma, t_sigma, meta (merged). An override
naming an unknown id/group/kind raises (typos must not silently do nothing).

Double counting (ADR-5): an observation that is active (hard/prob) together with any observation it depends on
(transitively) is refused with DoubleCountingError, unless the dependent's meta has allow_with_dependencies: true.
"""
from __future__ import annotations
import datetime as dt
import os
from dataclasses import replace
from typing import Any

import yaml

from ..api import Observation, ConstraintMode

HERE = os.path.dirname(__file__)
DEFAULT_PATH = os.path.join(HERE, 'registry.yaml')
SUPPORTED_SCHEMA = {1}
KINDS = {'radar_position', 'radar_position_alt', 'bto', 'bto_uncalibrated', 'bfo', 'bfo_warmup', 'bfo_logon', 'logon',
         'call', 'viirs_light', 'coverage', 'coverage_outline', 'fuel', 'fuel_derived', 'debris', 'limits'}
CONFIDENCE = {'established', 'reproduced', 'candidate', 'speculative'}
CLASSES = {'measurement', 'derived', 'interpretation', 'assumption'}
REQUIRED = ('id', 'kind', 't_utc', 'value', 'sigma', 'model', 'source', 'confidence', 'mode', 'class')
EPOCH = dt.datetime(2014, 3, 7, tzinfo=dt.timezone.utc)


class RegistryError(ValueError):
    pass


class DoubleCountingError(RegistryError):
    pass


def parse_time(s) -> float | None:
    if s is None:
        return None
    if isinstance(s, (int, float)):
        return float(s)
    t = dt.datetime.fromisoformat(str(s).replace('Z', '+00:00'))
    if t.tzinfo is None:
        t = t.replace(tzinfo=dt.timezone.utc)
    return (t - EPOCH).total_seconds()


class Registry:
    def __init__(self, observations: list[Observation], header: dict, records: list[dict]):
        self.observations = observations
        self.header = header
        self.records = records
        self.by_id = {o.id: o for o in observations}

    def active(self):
        return [o for o in self.observations if _mode(o) in ('hard', 'prob')]

    def summary(self):
        out = {}
        for o in self.observations:
            out.setdefault(o.kind, {}).setdefault(_mode(o), 0)
            out[o.kind][_mode(o)] += 1
        return out


def _mode(o: Observation) -> str:
    return o.mode.value if isinstance(o.mode, ConstraintMode) else str(o.mode)


def validate_records(doc: dict) -> list[str]:
    errs = []
    if doc.get('schema_version') not in SUPPORTED_SCHEMA:
        errs.append(f"unsupported schema_version {doc.get('schema_version')!r}")
    if not doc.get('registry_version'):
        errs.append('missing registry_version')
    recs = doc.get('observations') or []
    ids = set()
    for i, r in enumerate(recs):
        rid = r.get('id', f'#{i}')
        for k in REQUIRED:
            if k not in r:
                errs.append(f'{rid}: missing field {k}')
        if rid in ids:
            errs.append(f'{rid}: duplicate id')
        ids.add(rid)
        if r.get('kind') not in KINDS:
            errs.append(f"{rid}: unknown kind {r.get('kind')!r}")
        if r.get('confidence') not in CONFIDENCE:
            errs.append(f"{rid}: bad confidence {r.get('confidence')!r}")
        if r.get('class') not in CLASSES:
            errs.append(f"{rid}: bad class {r.get('class')!r}")
        try:
            ConstraintMode(r.get('mode'))
        except ValueError:
            errs.append(f"{rid}: bad mode {r.get('mode')!r}")
        try:
            parse_time(r.get('t_utc'))
        except (ValueError, TypeError):
            errs.append(f"{rid}: bad t_utc {r.get('t_utc')!r}")
        if not str(r.get('source', '')).strip():
            errs.append(f'{rid}: empty source')
    for r in recs:
        for d in r.get('depends_on') or []:
            if d not in ids:
                errs.append(f"{r.get('id')}: depends_on unknown id {d}")
    # cycles
    graph = {r.get('id'): list(r.get('depends_on') or []) for r in recs}
    state = {}

    def visit(n, stack):
        if state.get(n) == 1:
            errs.append(f'depends_on cycle: {" -> ".join(stack + [n])}'); return
        if state.get(n) == 2:
            return
        state[n] = 1
        for m in graph.get(n, []):
            visit(m, stack + [n])
        state[n] = 2
    for n in graph:
        visit(n, [])
    return errs


def ancestors(obs_by_id: dict, oid: str) -> set:
    out, todo = set(), list(obs_by_id[oid].depends_on)
    while todo:
        d = todo.pop()
        if d in out or d not in obs_by_id:
            continue
        out.add(d); todo.extend(obs_by_id[d].depends_on)
    return out


def check_double_counting(observations: list[Observation]):
    by = {o.id: o for o in observations}
    act = {o.id for o in observations if _mode(o) in ('hard', 'prob')}
    bad = []
    for oid in act:
        o = by[oid]
        if (o.meta or {}).get('allow_with_dependencies'):
            continue
        clash = ancestors(by, oid) & act
        if clash:
            bad.append(f'{oid} (depends on active {sorted(clash)})')
    if bad:
        raise DoubleCountingError('double counting refused: ' + '; '.join(sorted(bad)) +
                                  ' - set one of them to diag/off, or meta.allow_with_dependencies')


def _to_obs(r: dict) -> Observation:
    meta = dict(r.get('meta') or {})
    meta['evidence_class'] = r['class']          # measurement | derived | interpretation | assumption
    meta.setdefault('class', r['class'])         # coverage layers keep their provenance class (ADR-9) in meta.class
    if r.get('t_utc') is not None:
        meta['t_utc'] = r['t_utc']
    return Observation(id=r['id'], kind=r['kind'], t=parse_time(r.get('t_utc')), t_sigma=float(r.get('t_sigma') or 0.0),
                       value=r['value'], sigma=r['sigma'], model=r['model'], source=r['source'],
                       confidence=r['confidence'], mode=ConstraintMode(r['mode']), tol_sigma=float(r.get('tol_sigma', 3.0)),
                       depends_on=list(r.get('depends_on') or []), group=r.get('group'), geo=r.get('geo'),
                       notes=r.get('notes', ''), meta=meta)


def apply_overrides(observations: list[Observation], overrides: Any) -> list[Observation]:
    if not overrides:
        return observations
    if isinstance(overrides, list):       # list of {'match': key, ...} or (key, value) pairs
        items = [(x['match'], {k: v for k, v in x.items() if k != 'match'}) if isinstance(x, dict) else tuple(x)
                 for x in overrides]
    else:
        items = list(overrides.items())
    ids = {o.id for o in observations}; kinds = {o.kind for o in observations}; groups = {o.group for o in observations}

    def rank(key):
        return 0 if key == '*' else 1 if key.startswith('kind:') else 2 if key.startswith('group:') else 3
    for key, _ in items:
        ok = key == '*' or (key.startswith('kind:') and key[5:] in kinds) or \
            (key.startswith('group:') and key[6:] in groups) or key in ids
        if not ok:
            raise RegistryError(f'override {key!r} matches no observation')
    items.sort(key=lambda kv: rank(kv[0]))
    out = []
    for o in observations:
        for key, val in items:
            hit = key == '*' or key == f'kind:{o.kind}' or key == f'group:{o.group}' or key == o.id
            if not hit:
                continue
            if isinstance(val, str):
                val = {'mode': val}
            kw = {}
            if 'mode' in val:
                kw['mode'] = ConstraintMode(val['mode'])
            for k in ('sigma', 'tol_sigma', 't_sigma', 'value'):
                if k in val:
                    kw[k] = val[k]
            if 'meta' in val:
                kw['meta'] = {**(o.meta or {}), **val['meta']}
            o = replace(o, **kw)
        out.append(o)
    return out


def load_registry(path: str | None = None, overrides: Any = None, check: bool = True) -> Registry:
    path = path or DEFAULT_PATH
    with open(path) as f:
        doc = yaml.safe_load(f)
    errs = validate_records(doc)
    if errs:
        raise RegistryError(f'{path}: ' + '; '.join(errs))
    recs = doc['observations']
    obs = [_to_obs(r) for r in recs]
    obs = apply_overrides(obs, overrides)
    if check:
        check_double_counting(obs)
    header = {k: v for k, v in doc.items() if k != 'observations'}
    return Registry(obs, header, recs)


def load_observations(path: str | None = None, overrides: Any = None, config: dict | None = None) -> list[Observation]:
    """List of Observations. `config` may be an experiment config dict with evidence.overrides (or
    model.evidence.overrides)."""
    if config is not None and overrides is None:
        ev = config.get('evidence') or (config.get('model') or {}).get('evidence') or {}
        overrides = ev.get('overrides')
        path = path or ev.get('path')
    return load_registry(path, overrides).observations
