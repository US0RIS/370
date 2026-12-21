"""Experiment configuration: YAML schema, presets (extends), validation, constraint rules, time parsing.

The JSON schema below is the single source of truth; configs/experiments/schema.json is generated from it
(`python -m mh370engine.runtime.config --write-schema`).
"""
from __future__ import annotations
import copy, fnmatch, glob, json, os, re, sys
from dataclasses import replace
import yaml

from ..api import Observation, ConstraintMode

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
PRESET_DIR = os.path.join(ROOT, 'configs', 'experiments')

_dist = {'oneOf': [{'type': 'number'}, {'type': 'object', 'properties': {
    'dist': {'enum': ['normal', 'uniform', 'angle', 'fixed', 'truncnormal', 'bernoulli']},
    'mu': {'type': 'number'}, 'sd': {'type': 'number', 'exclusiveMinimum': 0}, 'lo': {'type': 'number'}, 'hi': {'type': 'number'},
    'value': {'type': 'number'}, 'p': {'type': 'number', 'minimum': 0, 'maximum': 1},
    'anchor': {'type': 'string', 'description': 'observation id whose value supplies the mean (lat/lon)'},
    'field': {'type': 'string'}, 'sd_m': {'type': 'number'},
    'core_ref': {'type': 'string', 'description': "'module:ATTR' numeric constant from the core supplying the mean"},
    'fuel_plus_ref': {'type': 'string', 'description': "mass only: mass0 = fuel0 + constant at 'module:ATTR' (e.g. ZFW)"},
    'fuel_plus': {'type': 'number'},
    'sd_ref': {'type': 'string'}, 'offset_ref': {'type': 'string'}}}]}
_time = {'oneOf': [{'type': 'number'}, {'type': 'string', 'description': "'HH:MM:SS[.s]' on 7 Mar, '+1d HH:MM:SS' for 8 Mar, or ISO 'YYYY-MM-DDTHH:MM:SSZ'"},
                   {'type': 'object', 'properties': {'anchor': {'type': 'string'}}, 'required': ['anchor']}]}
_obj = {'type': 'object'}

SCHEMA = {
    '$schema': 'https://json-schema.org/draft/2020-12/schema',
    '$id': 'mh370engine/experiment.schema.json',
    'title': 'MH370 engine experiment',
    'type': 'object',
    'required': ['name'],
    'additionalProperties': False,
    'properties': {
        'name': {'type': 'string'},
        'preset': {'type': 'string'},
        'description': {'type': 'string'},
        'extends': {'type': 'string', 'description': "preset id (A..H) or path of a YAML to deep-merge under this one"},
        'seed': {'type': 'integer', 'minimum': 0},
        'replicas': {'type': 'integer', 'minimum': 1, 'description': 'independent SMC replicas (different seeds) per run variant'},
        'workers': {'type': 'integer', 'minimum': 0, 'description': 'parallel worker processes (one replica each at a time); 0 = one per CPU core (memory permitting)'},
        'store': {'type': 'string'},
        'model': {'type': 'object', 'additionalProperties': False, 'properties': {
            'propagator': {'type': 'object', 'properties': {'factory': {'type': 'string'}, 'kwargs': _obj}},
            'observation_models': {'type': 'object', 'properties': {'factory': {'type': 'string'}, 'kwargs': _obj}},
            'evidence': {'type': 'object', 'properties': {'loader': {'type': 'string'}, 'kwargs': _obj}},
            'observations_inline': {'type': 'array', 'items': _obj, 'description': 'synthetic observations (tests only)'},
            'observations_factory': {'type': 'string', 'description': "'module:function' turning observations_inline into Observations"},
            'tier': {'type': 'integer', 'minimum': 0, 'maximum': 2},
            'dt': {'type': 'number', 'exclusiveMinimum': 0},
            'merge_window': {'type': 'number', 'minimum': 0},
            't0': _time, 't_end': _time,
            'prior': {'type': 'object', 'properties': {
                'start': {'type': 'object', 'properties': {k: _dist for k in ('lat', 'lon', 'alt', 'trk', 'mass', 'fuel')},
                          'required': ['lat', 'lon', 'alt', 'trk', 'mass', 'fuel']},
                'lateral_modes': {'type': 'object', 'additionalProperties': {'type': 'number', 'minimum': 0}},
                'speed_modes': {'type': 'object', 'additionalProperties': {'type': 'number', 'minimum': 0}},
                'speed_ranges': {'type': 'object', 'additionalProperties': _dist},
                'lat_param': _dist, 'leg0_lat_param': _dist, 'alt': _dist, 'vs': _dist, 'bank': _dist,
                'turn_dir_p': {'type': 'array', 'items': {'type': 'number'}, 'minItems': 3, 'maxItems': 3},
                'changes_per_hour': {'type': 'number', 'minimum': 0},
                'change_types': {'type': 'object', 'additionalProperties': {'type': 'number', 'minimum': 0}},
                'max_events': {'type': 'integer', 'minimum': 0, 'maximum': 40},
                'nuisance': {'type': 'object', 'additionalProperties': _dist}},
                'required': ['start']}}},
        'constraints': {'type': 'object', 'additionalProperties': False, 'properties': {
            'rules': {'type': 'array', 'items': {'type': 'object', 'additionalProperties': False, 'properties': {
                'match': {'type': 'object', 'description': "keys: id (glob), kind, group, model, confidence, meta.<key>; list = any-of"},
                'mode': {'enum': ['hard', 'prob', 'diag', 'off']},
                'tol_sigma': {'type': 'number', 'exclusiveMinimum': 0},
                'sigma': {}, 'sigma_scale': {'type': 'number', 'exclusiveMinimum': 0},
                'meta': _obj, 'note': {'type': 'string'}}, 'required': ['match']}}}},
        'solver': {'type': 'object', 'additionalProperties': False, 'properties': {
            'pipeline': {'type': 'array', 'items': {'enum': ['smc', 'backward', 'mitm', 'pt', 'feasibility', 'contradiction',
                                                             'reachability', 'ranking', 'diagnostics']}},
            'smc': _obj, 'pt': _obj, 'feasibility': _obj, 'contradiction': _obj, 'dedup': _obj, 'ranking': _obj,
            'backward': _obj, 'mitm': _obj, 'n_posterior_store': {'type': 'integer', 'minimum': 0}}},
        'ablation': {'type': 'object', 'properties': {
            'mode': {'enum': ['remove_each_group']}, 'groups': {'oneOf': [{'type': 'array', 'items': {'type': 'string'}}, {'const': 'all'}]},
            'include_baseline': {'type': 'boolean'}}},
        'sweep': {'type': 'object', 'properties': {
            'variants': {'type': 'array', 'items': {'type': 'object', 'properties': {'label': {'type': 'string'}, 'set': _obj},
                                                     'required': ['label', 'set']}}}},
        'budgets': {'type': 'object', 'properties': {'wall_s': {'type': 'number'}, 'max_evals': {'type': 'number'},
                                                     'max_particles': {'type': 'integer'}}},
        'resources': {'type': 'object', 'properties': {'max_rss_mb': {'type': 'number'}, 'max_sys_mem_pct': {'type': 'number'},
                                                       'threads_per_worker': {'type': 'integer'}, 'nice': {'type': 'integer'},
                                                       'monitor_every_s': {'type': 'number'}, 'gpu': {'type': 'boolean'}}},
        'checkpoint': {'type': 'object', 'properties': {'every_units': {'type': 'integer', 'minimum': 1},
                                                        'every_s': {'type': 'number'}, 'keep': {'type': 'integer', 'minimum': 1},
                                                        'dir': {'type': 'string'}}},
        'analysis': {'type': 'object', 'properties': {'vmax_mps': {'type': 'number'}}},
    }}


# ----------------------------------------------------------------------------------------------- time parsing
def parse_time(v, observations: dict | None = None) -> float:
    """Seconds since 2014-03-07T00:00Z."""
    if isinstance(v, (int, float)): return float(v)
    if isinstance(v, dict) and 'anchor' in v:
        o = (observations or {}).get(v['anchor'])
        if o is None or o.t is None: raise ValueError(f"time anchor {v['anchor']!r}: no timed observation with that id")
        return float(o.t) + float(v.get('offset', 0.0))
    s = str(v).strip()
    m = re.fullmatch(r'(\+1d\s+)?(\d{1,2}):(\d{2}):(\d{2}(?:\.\d+)?)', s)
    if m:
        return (86400 if m.group(1) else 0) + int(m.group(2)) * 3600 + int(m.group(3)) * 60 + float(m.group(4))
    m = re.fullmatch(r'2014-03-0([78])T(\d{2}):(\d{2}):(\d{2}(?:\.\d+)?)Z?', s)
    if m:
        return (int(m.group(1)) - 7) * 86400 + int(m.group(2)) * 3600 + int(m.group(3)) * 60 + float(m.group(4))
    raise ValueError(f'cannot parse time {v!r}')


# ----------------------------------------------------------------------------------------------- load / merge
def deep_merge(base: dict, over: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in (over or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict): out[k] = deep_merge(out[k], v)
        else: out[k] = copy.deepcopy(v)
    return out


def list_presets() -> list[dict]:
    out = []
    for p in sorted(glob.glob(os.path.join(PRESET_DIR, '[A-H]_*.yaml'))):
        d = yaml.safe_load(open(p))
        out.append({'id': os.path.basename(p)[0], 'name': d.get('name'), 'path': p, 'description': d.get('description', '')})
    return out


def preset_path(pid: str) -> str:
    m = glob.glob(os.path.join(PRESET_DIR, f'{pid}_*.yaml'))
    if not m: raise FileNotFoundError(f'no preset {pid!r} in {PRESET_DIR}')
    return m[0]


def _resolve_extends(d: dict, base_dir: str, depth=0) -> dict:
    if depth > 8: raise ValueError('extends chain too deep')
    ext = d.get('extends')
    if not ext: return d
    p = preset_path(ext) if re.fullmatch(r'[A-H]', ext) else (ext if os.path.isabs(ext) else os.path.join(base_dir, ext))
    if not os.path.exists(p) and os.path.exists(os.path.join(ROOT, ext)): p = os.path.join(ROOT, ext)
    base = _resolve_extends(yaml.safe_load(open(p)), os.path.dirname(p), depth + 1)
    child = {k: v for k, v in d.items() if k != 'extends'}
    merged = deep_merge(base, child)
    merged.pop('extends', None)
    # rules lists are concatenated (base first) rather than replaced, so a child adds overrides
    if 'constraints' in base and 'constraints' in child and 'rules' in child['constraints']:
        merged['constraints']['rules'] = list(base['constraints'].get('rules', [])) + list(child['constraints']['rules'])
    return merged


def load_config(src) -> dict:
    if isinstance(src, dict):
        d, base_dir = copy.deepcopy(src), ROOT
    else:
        p = src
        if re.fullmatch(r'[A-H]', str(src)): p = preset_path(src)
        d = yaml.safe_load(open(p)); base_dir = os.path.dirname(os.path.abspath(p))
    d = _resolve_extends(d, base_dir)
    errs = validate_config(d)
    if errs: raise ValueError('invalid experiment config:\n  ' + '\n  '.join(errs))
    return d


def _normalise(d: dict) -> dict:
    """YAML 1.1 turns a bare `off` into False: accept it for constraint modes."""
    for r in (d.get('constraints') or {}).get('rules', []) or []:
        if r.get('mode') is False: r['mode'] = 'off'
    return d


def validate_config(d: dict) -> list[str]:
    _normalise(d)
    errs = []
    try:
        import jsonschema
        v = jsonschema.Draft202012Validator(SCHEMA)
        for e in sorted(v.iter_errors(d), key=lambda e: list(e.path)):
            errs.append(f"{'/'.join(map(str, e.path)) or '<root>'}: {e.message}")
    except ImportError:
        if 'name' not in d: errs.append('<root>: name is required')
    # semantic checks
    pl = (d.get('solver') or {}).get('pipeline', ['smc'])
    if 'mitm' in pl and not (d.get('solver', {}).get('mitm') or {}).get('t_junction'):
        errs.append('solver/mitm: t_junction is required for the mitm step')
    if 'model' not in d or 'prior' not in d.get('model', {}):
        errs.append('model/prior: required (start-state prior)')
    for r in (d.get('constraints') or {}).get('rules', []):
        for k in r.get('match', {}):
            if k not in ('id', 'kind', 'group', 'model', 'confidence') and not k.startswith('meta.'):
                errs.append(f'constraints/rules: unknown match key {k!r}')
    return errs


def config_schema() -> dict:
    return copy.deepcopy(SCHEMA)


def write_schema(path=os.path.join(PRESET_DIR, 'schema.json')):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(SCHEMA, open(path, 'w'), indent=1)
    return path


# ----------------------------------------------------------------------------------------------- constraint rules
def _match(o: Observation, m: dict) -> bool:
    for k, want in m.items():
        if k == 'id': have = o.id
        elif k.startswith('meta.'): have = (o.meta or {}).get(k[5:])
        else: have = getattr(o, k, None)
        wants = want if isinstance(want, list) else [want]
        if k == 'id':
            if not any(fnmatch.fnmatch(str(have), str(w)) for w in wants): return False
        elif have not in wants: return False
    return True


def apply_rules(observations: list[Observation], rules: list[dict]) -> tuple[list[Observation], list[dict]]:
    """Apply constraint rules in order (later rules win). Returns (new observations, audit log)."""
    out, audit = [], []
    for o in observations:
        o2 = o; applied = []
        for i, r in enumerate(rules or []):
            if not _match(o2, r.get('match', {})): continue
            kw = {}
            if 'mode' in r: kw['mode'] = ConstraintMode(r['mode'])
            if 'tol_sigma' in r: kw['tol_sigma'] = float(r['tol_sigma'])
            if 'sigma' in r: kw['sigma'] = r['sigma']
            if 'sigma_scale' in r:
                s = o2.sigma
                try:
                    import numpy as np
                    kw['sigma'] = (np.asarray(s, float) * float(r['sigma_scale'])).tolist() if not isinstance(s, (int, float)) else s * float(r['sigma_scale'])
                except (TypeError, ValueError):
                    raise ValueError(f'sigma_scale cannot be applied to non-numeric sigma of {o2.id}')
            if 'meta' in r: kw['meta'] = {**(o2.meta or {}), **r['meta']}
            o2 = replace(o2, **kw); applied.append(i)
        out.append(o2)
        audit.append({'id': o.id, 'kind': o.kind, 'group': o.group, 'mode': (o2.mode.value if isinstance(o2.mode, ConstraintMode) else o2.mode),
                      'tol_sigma': o2.tol_sigma, 'rules': applied})
    _check_depends(out)
    return out, audit


def _check_depends(obs: list[Observation]):
    """ADR-5: refuse to activate an observation together with one it is derived from (double counting)."""
    active = {o.id for o in obs if (o.mode.value if isinstance(o.mode, ConstraintMode) else o.mode) in ('hard', 'prob')}
    for o in obs:
        if o.id in active:
            both = active.intersection(o.depends_on or [])
            if both:
                raise ValueError(f'{o.id} is active together with {sorted(both)} it depends on (double counting, ADR-5)')


if __name__ == '__main__':
    if '--write-schema' in sys.argv: print(write_schema())
