"""Connects experiment configs to the core modules (evidence, obs, traj) strictly through api.py types.

Resolution order (first that exists wins); all are overridable with explicit 'module:attr' factories in the config:
  propagator : model.propagator.factory | mh370engine.traj: make_propagator, LegPropagator, Propagator
  models     : model.observation_models.factory | mh370engine.obs: get_models, make_models, MODELS, load_models
  evidence   : model.evidence.loader | mh370engine.evidence: load_observations, load_registry, load
  synthetic  : model.observations_inline + model.observations_factory (tests only)
A factory may be a class (instantiated with kwargs), a function (called with kwargs) or an object/dict (used as is).
"""
from __future__ import annotations
import copy, importlib, math
import numpy as np

from ..api import Observation, ConstraintMode
from ..solver.program import ProgramSpace
from ..solver.problem import Problem
from .config import parse_time, apply_rules


class CoreNotAvailable(RuntimeError):
    pass


def resolve(ref: str):
    mod, _, attr = ref.partition(':')
    m = importlib.import_module(mod)
    if not attr: return m
    obj = m
    for part in attr.split('.'): obj = getattr(obj, part)
    return obj


def _instantiate(obj, kwargs):
    if isinstance(obj, type) or callable(obj) and not hasattr(obj, 'loglik') and not hasattr(obj, 'propagate'):
        return obj(**(kwargs or {}))
    return obj


def _auto(module, names, what):
    try:
        m = importlib.import_module(module)
    except ImportError as e:
        raise CoreNotAvailable(f'{what}: core module {module} not importable ({e})')
    for n in names:
        if hasattr(m, n): return getattr(m, n), f'{module}:{n}'
    raise CoreNotAvailable(f'{what}: {module} has none of {names}')


def load_propagator(cfg):
    pc = (cfg.get('model') or {}).get('propagator') or {}
    if pc.get('factory'):
        return _instantiate(resolve(pc['factory']), pc.get('kwargs')), pc['factory']
    obj, ref = _auto('mh370engine.traj', ('make_propagator', 'LegPropagator', 'Propagator'), 'propagator')
    return _instantiate(obj, pc.get('kwargs')), ref


def load_models(cfg) -> tuple[dict, str]:
    mc = (cfg.get('model') or {}).get('observation_models') or {}
    if mc.get('factory'):
        obj, ref = resolve(mc['factory']), mc['factory']
    else:
        obj, ref = _auto('mh370engine.obs', ('get_models', 'make_models', 'MODELS', 'load_models'), 'observation models')
    models = obj(**(mc.get('kwargs') or {})) if callable(obj) and not isinstance(obj, dict) else obj
    if isinstance(models, (list, tuple)): models = {m.name: m for m in models}
    return dict(models), ref


def load_observations(cfg) -> tuple[list[Observation], str]:
    m = cfg.get('model') or {}
    if m.get('observations_inline') is not None:
        if not m.get('observations_factory'):
            raise ValueError('observations_inline needs observations_factory (synthetic data is test-only)')
        return list(resolve(m['observations_factory'])(m['observations_inline'])), m['observations_factory'] + ' (inline, synthetic)'
    ec = m.get('evidence') or {}
    if ec.get('loader'):
        obj, ref = resolve(ec['loader']), ec['loader']
    else:
        obj, ref = _auto('mh370engine.evidence', ('load_observations', 'load_registry', 'load'), 'evidence registry')
    obs = obj(**(ec.get('kwargs') or {}))
    if isinstance(obs, dict): obs = list(obs.values())
    if hasattr(obs, 'observations'): obs = obs.observations
    return list(obs), ref


# --------------------------------------------------------------------------------------------- prior anchors
def _latlon_of(o: Observation):
    v = o.value
    if isinstance(v, dict):
        if 'lat' in v and 'lon' in v: return float(v['lat']), float(v['lon'])
    if isinstance(v, (list, tuple)) and len(v) >= 2: return float(v[0]), float(v[1])
    g = o.geo if isinstance(o.geo, dict) else {}
    if 'lat' in g and 'lon' in g: return float(g['lat']), float(g['lon'])
    raise ValueError(f'anchor {o.id}: cannot read lat/lon from its value/geo')


def resolve_dist(spec, obs_by_id: dict, field: str):
    """Turn {anchor: OBS-ID, field: lat|lon, sd_m} or {core_ref, sd_ref, offset_ref} into a concrete dist spec."""
    if not isinstance(spec, dict): return spec
    if 'anchor' in spec:
        o = obs_by_id.get(spec['anchor'])
        if o is None: raise ValueError(f"prior anchor {spec['anchor']!r} not among the loaded observations")
        lat, lon = _latlon_of(o)
        f = spec.get('field', field)
        mu = lat if f == 'lat' else lon
        if 'sd' in spec: sd = float(spec['sd'])
        else:
            sd_m = float(spec.get('sd_m', o.sigma if isinstance(o.sigma, (int, float)) else 1852.0))
            sd = sd_m / 111195.0 / (1.0 if f == 'lat' else max(math.cos(math.radians(lat)), 1e-3))
        return {'dist': 'normal', 'mu': mu, 'sd': sd}
    if 'fuel_plus_ref' in spec:
        return {'fuel_plus': float(resolve(spec['fuel_plus_ref']))}
    if 'core_ref' in spec:
        mu = float(resolve(spec['core_ref'])) + (float(resolve(spec['offset_ref'])) if spec.get('offset_ref') else 0.0)
        if spec.get('sd_ref') or 'sd' in spec:
            return {'dist': 'normal', 'mu': mu, 'sd': float(resolve(spec['sd_ref'])) if spec.get('sd_ref') else float(spec['sd'])}
        return {'dist': 'fixed', 'value': mu}
    return spec


def build_problem(cfg: dict, propagator=None, models=None, observations=None, direction=1, t0=None, t_end=None,
                  extra_rules=None):
    """Returns (Problem, info dict). Loads core components unless given."""
    info = {}
    if propagator is None: propagator, info['propagator'] = load_propagator(cfg)
    if models is None: models, info['models'] = load_models(cfg)
    if observations is None: observations, info['evidence'] = load_observations(cfg)
    rules = list((cfg.get('constraints') or {}).get('rules', [])) + list(extra_rules or [])
    obs, audit = apply_rules(observations, rules)
    info['constraint_audit'] = audit
    by_id = {o.id: o for o in obs}
    m = cfg['model']
    t0 = parse_time(m['t0'], by_id) if t0 is None else t0
    t_end = parse_time(m['t_end'], by_id) if t_end is None else t_end
    pr = copy.deepcopy(m['prior'])
    pr['start'] = {k: resolve_dist(v, by_id, k) for k, v in pr['start'].items()}
    pr.setdefault('nuisance', {})
    # nuisance priors declared by observation models (e.g. a BFO bias) unless the config overrides them
    for mdl in models.values():
        for k, v in (getattr(mdl, 'nuisance_priors', None) or {}).items():
            pr['nuisance'].setdefault(k, v)
    for k, v in list(pr['nuisance'].items()): pr['nuisance'][k] = resolve_dist(v, by_id, k)
    space = ProgramSpace.from_config(pr, t0=t0, t_end=t_end, direction=direction)
    missing = sorted({o.model for o in obs if (o.mode.value if isinstance(o.mode, ConstraintMode) else o.mode) in ('hard', 'prob', 'diag')} - set(models))
    if missing: raise CoreNotAvailable(f'observation models not loaded: {missing}')
    pb = Problem(space, propagator, obs, models, dt=float(m.get('dt', 60.0)), tier=int(m.get('tier', 1)),
                 merge_window=float(m.get('merge_window', 180.0)))
    info['stages'] = [{'index': s.index, 't': s.t, 'label': s.label, 'hard': [o.id for o in s.hard], 'prob': [o.id for o in s.prob]} for s in pb.stages]
    info['skipped'] = pb.skipped
    info['observations'] = [{'id': o.id, 'kind': o.kind, 't': o.t, 'group': o.group, 'geo': o.geo,
                             'value': o.value if isinstance(o.value, (int, float, str, list, tuple, dict)) else None,
                             'mode': (o.mode.value if isinstance(o.mode, ConstraintMode) else o.mode)} for o in obs]
    return pb, info
