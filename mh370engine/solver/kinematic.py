"""Tier-0 kinematic propagator used ONLY as a proposal generator for backward reconstruction when the core
propagator does not declare `supports_backward` (ADR-13). Every candidate produced with it is re-verified forwards
with the real propagator before anything is reported.

Physics (tier 0): TAS from Mach with temperature from the ERA5 cube if available (else ISA), CAS -> Mach via the
standard compressible formula, optional ERA5 wind, coordinated turns at the leg bank angle, linear climb/descent at
the leg vertical speed, great-circle stepping. LRC needs the performance tables (mh370engine.physics.b777); without
them LRC legs are marked invalid rather than approximated. Fuel is carried unchanged (no burn model at tier 0).
"""
from __future__ import annotations
import numpy as np

from ..api import StateHistory, TrajectoryParams

G0 = 9.80665


class KinematicPropagator:
    supports_backward = True
    tier0_only = True

    def __init__(self, atmosphere=None, substep: float = 30.0, use_wind: bool = True):
        from ..physics import geo, atmosphere as atm, b777
        self.geo, self.atm, self.b777 = geo, atm, b777
        self.A = atmosphere; self.substep = substep; self.use_wind = use_wind and atmosphere is not None
        self.perf = None

    def _tas(self, smode, sparam, alt, t, lat, lon, mass):
        if self.A is not None:
            s = self.A.sample_alt(t, alt, lat, lon); T = s['T']; u, v = s['u'], s['v']
        else:
            T = self.atm.isa_temperature(alt); u = v = np.zeros_like(alt)
        p = self.atm.isa_pressure(alt)
        mach = np.where(smode == 0, sparam, np.nan)
        m1 = smode == 1
        if m1.any(): mach = np.where(m1, self.b777.mach_from_cas(np.where(m1, sparam, 150.0), p), mach)
        m2 = smode == 2
        if m2.any():
            try:
                if self.perf is None: self.perf = self.b777.Performance()
                mach = np.where(m2, self.perf.lrc_mach(mass, alt / 30.48) * sparam, mach)
            except Exception:
                pass  # stays NaN -> invalid
        tas = self.b777.tas_from_mach(mach, T)
        if not self.use_wind: u = v = np.zeros_like(tas)
        return tas, u, v

    def propagate(self, params: TrajectoryParams, t_grid, tier: int = 0) -> StateHistory:
        d = int(getattr(params, 'direction', 1)); t_grid = np.asarray(t_grid, float)
        N = len(params.lat0); T = len(t_grid); cols = np.arange(N)
        st = lambda name: np.stack([np.broadcast_to(np.asarray(getattr(l, name), float), (N,)) for l in params.legs])
        tend, latm, latp, sm, sp, at, vsr, bank = (st(k) for k in ('t_end', 'lateral', 'lat_param', 'speed_mode', 'speed_param',
                                                                   'alt_target', 'vs', 'bank'))
        lat, lon, alt, trk = (np.asarray(x, float).copy() for x in (params.lat0, params.lon0, params.alt0, params.trk0))
        mass = np.asarray(params.mass0, float).copy(); fuel = np.asarray(params.fuel0, float).copy()
        names = ('lat', 'lon', 'alt', 'tas', 'gs', 'hdg', 'trk', 'vs', 'bank', 'mass', 'fuel')
        out = {k: np.zeros((T, N)) for k in names}; legi = np.zeros((T, N), int)
        valid = np.ones(N, bool); why = np.array([''] * N, dtype=object)
        t = float(t_grid[0])

        def active(tt):
            passed = tt >= tend if d == 1 else tt <= tend
            return np.argmax(~passed, axis=0)

        gs = np.zeros(N); tas = np.zeros(N); vz = np.zeros(N)
        for k in range(T):
            tk = float(t_grid[k])
            while (tk - t) * d > 1e-9:
                h = min(self.substep, abs(tk - t)) * d
                j = active(t + 0.5 * h)
                tas, u, v = self._tas(sm[j, cols], sp[j, cols], alt, t, lat, lon, mass)
                bad = ~np.isfinite(tas)
                if bad.any(): valid &= ~bad; why[bad] = 'tier0: speed mode unsupported'; tas = np.where(bad, 200.0, tas)
                tgt = latp[j, cols]
                dlt = (tgt - trk + 540) % 360 - 180
                rate = np.degrees(G0 * np.tan(np.radians(bank[j, cols])) / np.maximum(tas, 50.0))
                trk = (trk + np.clip(dlt, -rate * abs(h), rate * abs(h))) % 360
                # track modes: ground track = trk; wind triangle for GS
                tr = np.radians(trk)
                cross = -u * np.cos(tr) + v * np.sin(tr); along = u * np.sin(tr) + v * np.cos(tr)
                gs = tas * np.cos(np.arcsin(np.clip(cross / np.maximum(tas, 1.0), -1, 1))) + along
                lat, lon = self.geo.gc_dest(lat, lon, (trk + (0.0 if d == 1 else 180.0)) % 360, gs * abs(h))
                dz = np.clip(at[j, cols] - alt, -vsr[j, cols] * abs(h), vsr[j, cols] * abs(h))
                vz = dz / abs(h); alt = alt + dz
                t += h
            j = active(t)
            for nm, val in (('lat', lat), ('lon', lon), ('alt', alt), ('tas', tas), ('gs', gs), ('hdg', trk), ('trk', trk),
                            ('vs', vz), ('bank', bank[j, cols]), ('mass', mass), ('fuel', fuel)):
                out[nm][k] = val
            legi[k] = j
        return StateHistory(t=t_grid, engines=np.full((T, N), 2), leg_index=legi, valid=valid, why=why,
                            t_exhaust=np.full(N, np.nan), **out)
