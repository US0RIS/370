"""Shared contract between engine workstreams (see docs/engine/ARCHITECTURE.md).

Conventions
-----------
* Time: float seconds since 2014-03-07T00:00:00Z (00:19 on 8 March = 87569 s).
* Angles: degrees; tracks/headings true unless a field says magnetic. Lat/lon WGS84 degrees.
* Lengths m, speeds m/s, altitude = pressure altitude in m (flight level FL = alt_m / 30.48), mass kg.
* Batched arrays: leading dimension N = number of particles.
"""
from __future__ import annotations
from dataclasses import dataclass, field
from enum import Enum
from typing import Protocol, Any
import numpy as np


class ConstraintMode(str, Enum):
    HARD = 'hard'    # indicator: inadmissible if |residual| > tol_sigma * sigma (or custom rule)
    PROB = 'prob'    # full log-likelihood
    DIAG = 'diag'    # computed and stored, does not affect weights
    OFF = 'off'      # not evaluated


@dataclass
class Observation:
    id: str                       # unique, stable, e.g. 'BTO-1941', 'RADAR-182212', 'VIIRS-185537'
    kind: str                     # 'radar_position' | 'bto' | 'bfo' | 'logon' | 'viirs_light' | 'coverage' | 'fuel' | 'debris' | ...
    t: float | None               # seconds since 2014-03-07Z (None for time-free constraints)
    t_sigma: float                # timestamp uncertainty (s)
    value: Any                    # measured value(s); kind-specific
    sigma: Any                    # measurement uncertainty; kind-specific
    model: str                    # name of the ObservationModel implementing it
    source: str                   # provenance (document, table, file + checksum)
    confidence: str               # 'established' | 'reproduced' | 'candidate' | 'speculative'
    mode: ConstraintMode = ConstraintMode.PROB
    tol_sigma: float = 3.0        # for HARD
    depends_on: list[str] = field(default_factory=list)   # ids of underlying observations (no double counting)
    group: str | None = None      # correlated group (shares nuisance parameters / counted once in ablation)
    geo: Any = None               # optional geographic info (point, polygon path, ...)
    notes: str = ''
    meta: dict = field(default_factory=dict)


LATERAL_MODES = ('LNAV', 'CTT', 'CMT', 'CTH', 'CMH', 'WPT', 'HOLD')
SPEED_MODES = ('MACH', 'CAS', 'LRC')


@dataclass
class Leg:
    """One autopilot 'leg'. Batched: every field may be an array of shape (N,)."""
    lateral: Any          # index into LATERAL_MODES (int array) or str
    lat_param: Any        # bearing/track/heading deg; for WPT: waypoint id index; for HOLD: inbound course
    speed_mode: Any       # index into SPEED_MODES
    speed_param: Any      # Mach, or CAS (m/s), or LRC multiplier (1.0 = LRC)
    alt_target: Any       # pressure altitude target (m)
    vs: Any               # climb/descent rate magnitude toward target (m/s)
    t_end: Any            # leg end time (s); last leg may be +inf (until fuel exhaustion / end of sim)
    bank: Any = 25.0      # bank angle for the turn INTO this leg (deg)
    turn_dir: Any = 0     # 0 shortest, -1 left, +1 right
    offset: Any = 0.0     # ADR-14 (optional): LNAV lateral offset (m, + right of the great circle)


@dataclass
class TrajectoryParams:
    """Batched trajectory program."""
    t0: np.ndarray        # (N,) start time
    lat0: np.ndarray      # (N,)
    lon0: np.ndarray
    alt0: np.ndarray      # (N,) m
    trk0: np.ndarray      # (N,) initial track deg
    mass0: np.ndarray     # (N,) kg at t0
    fuel0: np.ndarray     # (N,) kg at t0
    legs: list[Leg]       # length L (pad unused legs with t_end = -inf so they are skipped)
    nuisance: dict = field(default_factory=dict)  # e.g. {'bfo_bias': (N,), 'pda': (N,), 'viirs_related': (N,) bool}
    family: np.ndarray | None = None              # (N,) int family label
    direction: int = 1    # ADR-13 (optional): +1 forward in time; -1 backward from t0 (legs keep physical meaning)


@dataclass
class StateHistory:
    """Batched state on a common time grid t (T,). Arrays are (T, N)."""
    t: np.ndarray
    lat: np.ndarray
    lon: np.ndarray
    alt: np.ndarray          # pressure altitude m
    tas: np.ndarray          # m/s
    gs: np.ndarray           # m/s
    hdg: np.ndarray          # deg true
    trk: np.ndarray          # deg true
    vs: np.ndarray           # m/s
    bank: np.ndarray         # deg
    mass: np.ndarray         # kg
    fuel: np.ndarray         # kg
    engines: np.ndarray      # int: number of engines running (2,1,0)
    leg_index: np.ndarray    # int
    valid: np.ndarray        # (N,) bool: False if physics violated (reason in .why)
    why: np.ndarray | None = None   # (N,) object/str reason for invalid
    t_exhaust: np.ndarray | None = None   # (N,) time of MEFE (main engine fuel exhaustion), nan if none in window
    t_impact: np.ndarray | None = None    # ADR-14 (optional): (N,) time pressure altitude reached 0 after MEFE, nan if none
    t_flameout1: np.ndarray | None = None # ADR-14 (optional): (N,) time of the first engine flameout (tier 2), nan if none
    flags: np.ndarray | None = None       # ADR-14 (optional): (N,) int64 bit flags (traj/propagator.py FLAG_*)

    def at(self, tq: float | np.ndarray) -> dict:
        """Linear interpolation of all fields at time(s) tq. Returns dict of (len(tq), N) arrays."""
        tq = np.atleast_1d(np.asarray(tq, float))
        i = np.clip(np.searchsorted(self.t, tq) - 1, 0, len(self.t) - 2)
        w = ((tq - self.t[i]) / (self.t[i + 1] - self.t[i]))[:, None]
        out = {}
        for k in ('lat', 'lon', 'alt', 'tas', 'gs', 'vs', 'bank', 'mass', 'fuel'):
            a = getattr(self, k)
            out[k] = a[i] * (1 - w) + a[i + 1] * w
        for k in ('hdg', 'trk'):  # circular interpolation
            a = np.radians(getattr(self, k))
            s = np.sin(a[i]) * (1 - w) + np.sin(a[i + 1]) * w; c = np.cos(a[i]) * (1 - w) + np.cos(a[i + 1]) * w
            out[k] = np.degrees(np.arctan2(s, c)) % 360
        return out


class ObservationModel(Protocol):
    name: str
    def loglik(self, hist: StateHistory, obs: Observation, params: TrajectoryParams) -> tuple[np.ndarray, dict]:
        """Return (logL (N,), diagnostics dict with at least 'residual' (N,...) and 'predicted' (N,...)).
        Must respect obs.mode: HARD -> 0 or -inf; DIAG/OFF -> zeros (diagnostics still filled for DIAG)."""
        ...


class Propagator(Protocol):
    def propagate(self, params: TrajectoryParams, t_grid: np.ndarray, tier: int = 1) -> StateHistory: ...
