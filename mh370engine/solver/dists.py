"""Small vectorised prior distributions used by the leg-program prior (see program.py).

Spec format (YAML/JSON):  {dist: normal, mu, sd} | {dist: uniform, lo, hi} | {dist: angle} (uniform on [0,360), wraps)
| {dist: fixed, value} | {dist: truncnormal, mu, sd, lo, hi} | a bare number (= fixed).
"""
from __future__ import annotations
import math
import numpy as np
from scipy.special import ndtr

LOG2PI = math.log(2 * math.pi)


class Dist:
    kind = 'base'
    wrap = None          # period for circular variables (e.g. 360.0)
    fixed = False

    def sample(self, rng, n): raise NotImplementedError
    def logpdf(self, x): raise NotImplementedError
    def bounds(self):    # finite box for optimisers / coverage diagnostics
        raise NotImplementedError
    def scale(self):     # natural random-walk scale
        lo, hi = self.bounds(); return (hi - lo) / 10.0
    def to_spec(self): raise NotImplementedError


class Fixed(Dist):
    kind = 'fixed'; fixed = True
    def __init__(self, value): self.value = float(value)
    def sample(self, rng, n): return np.full(n, self.value)
    def logpdf(self, x): x = np.asarray(x, float); return np.where(np.isclose(x, self.value), 0.0, -np.inf)
    def bounds(self): return (self.value, self.value)
    def scale(self): return 0.0
    def to_spec(self): return {'dist': 'fixed', 'value': self.value}


class Normal(Dist):
    kind = 'normal'
    def __init__(self, mu, sd): self.mu, self.sd = float(mu), float(sd)
    def sample(self, rng, n): return rng.normal(self.mu, self.sd, n)
    def logpdf(self, x):
        z = (np.asarray(x, float) - self.mu) / self.sd
        return -0.5 * z * z - math.log(self.sd) - 0.5 * LOG2PI
    def bounds(self): return (self.mu - 4 * self.sd, self.mu + 4 * self.sd)
    def scale(self): return self.sd / 2.0
    def to_spec(self): return {'dist': 'normal', 'mu': self.mu, 'sd': self.sd}


class TruncNormal(Dist):
    kind = 'truncnormal'
    def __init__(self, mu, sd, lo, hi):
        self.mu, self.sd, self.lo, self.hi = map(float, (mu, sd, lo, hi))
        self._logZ = math.log(max(ndtr((self.hi - self.mu) / self.sd) - ndtr((self.lo - self.mu) / self.sd), 1e-300))
    def sample(self, rng, n):
        out = rng.normal(self.mu, self.sd, n); bad = (out < self.lo) | (out > self.hi)
        while bad.any():
            out[bad] = rng.normal(self.mu, self.sd, int(bad.sum())); bad = (out < self.lo) | (out > self.hi)
        return out
    def logpdf(self, x):
        x = np.asarray(x, float); z = (x - self.mu) / self.sd
        lp = -0.5 * z * z - math.log(self.sd) - 0.5 * LOG2PI - self._logZ
        return np.where((x >= self.lo) & (x <= self.hi), lp, -np.inf)
    def bounds(self): return (max(self.lo, self.mu - 4 * self.sd), min(self.hi, self.mu + 4 * self.sd))
    def scale(self): return min(self.sd, (self.hi - self.lo) / 4) / 2.0
    def to_spec(self): return {'dist': 'truncnormal', 'mu': self.mu, 'sd': self.sd, 'lo': self.lo, 'hi': self.hi}


class Uniform(Dist):
    kind = 'uniform'
    def __init__(self, lo, hi):
        self.lo, self.hi = float(lo), float(hi)
        if not self.hi > self.lo: raise ValueError(f'uniform needs hi > lo, got {lo}, {hi}')
        self._lp = -math.log(self.hi - self.lo)
    def sample(self, rng, n): return rng.uniform(self.lo, self.hi, n)
    def logpdf(self, x):
        x = np.asarray(x, float); return np.where((x >= self.lo) & (x <= self.hi), self._lp, -np.inf)
    def bounds(self): return (self.lo, self.hi)
    def to_spec(self): return {'dist': 'uniform', 'lo': self.lo, 'hi': self.hi}


class Angle(Dist):
    """Uniform on the circle [0, 360). Random walks wrap."""
    kind = 'angle'; wrap = 360.0
    def __init__(self, lo=0.0, hi=360.0):
        self.lo, self.hi = float(lo), float(hi)
        self.full = np.isclose(self.hi - self.lo, 360.0)
        self._lp = -math.log(self.hi - self.lo)
        if not self.full: self.wrap = None     # an arc sector behaves like a bounded uniform
    def sample(self, rng, n): return rng.uniform(self.lo, self.hi, n) % 360.0 if self.full else rng.uniform(self.lo, self.hi, n)
    def logpdf(self, x):
        x = np.asarray(x, float)
        if self.full: return np.where(np.isfinite(x), self._lp, -np.inf)
        return np.where((x >= self.lo) & (x <= self.hi), self._lp, -np.inf)
    def bounds(self): return (self.lo, self.hi)
    def to_spec(self): return {'dist': 'angle', 'lo': self.lo, 'hi': self.hi}


class Categorical:
    """Categorical over named options with weights; codes are indices into `universe`."""
    def __init__(self, weights: dict, universe: tuple):
        self.universe = tuple(universe)
        w = np.zeros(len(universe))
        for k, v in weights.items():
            if k not in universe: raise ValueError(f'unknown option {k!r}; allowed {universe}')
            w[universe.index(k)] = float(v)
        if w.sum() <= 0: raise ValueError('categorical weights must have positive sum')
        self.p = w / w.sum()
        self.codes = np.flatnonzero(self.p > 0)
        with np.errstate(divide='ignore'): self.logp = np.log(self.p)
    def sample(self, rng, n): return rng.choice(len(self.p), size=n, p=self.p).astype(np.int64)
    def logpmf(self, c): return self.logp[np.asarray(c, np.int64)]
    def to_spec(self): return {self.universe[i]: float(self.p[i]) for i in self.codes}


def make(spec) -> Dist:
    if isinstance(spec, Dist): return spec
    if isinstance(spec, (int, float)): return Fixed(spec)
    if not isinstance(spec, dict) or 'dist' not in spec: raise ValueError(f'bad distribution spec {spec!r}')
    d = spec['dist']
    if d == 'fixed': return Fixed(spec['value'])
    if d == 'normal': return Normal(spec['mu'], spec['sd'])
    if d == 'truncnormal': return TruncNormal(spec['mu'], spec['sd'], spec['lo'], spec['hi'])
    if d == 'uniform': return Uniform(spec['lo'], spec['hi'])
    if d == 'angle': return Angle(spec.get('lo', 0.0), spec.get('hi', 360.0))
    raise ValueError(f'unknown dist {d!r}')
