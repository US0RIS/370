"""ADS-B Exchange snapshot / trace handling.

Trace row layout (readsb trace_full): [dt_s, lat, lon, alt_baro|'ground'|None, gs_kt, track_deg, flags, baro_rate,
aircraft_dict|None, source_type, alt_geom_ft, geom_rate, ias, roll].
2016-era files: key "hex" instead of "icao", 9 columns, alt_geom inside the aircraft dict. Times are `timestamp` + dt_s (UNIX seconds).
"""
import numpy as np
from .geo import gc_dest

FT = 0.3048
WIDE_TWIN = ('B77', 'B78', 'A33', 'A35', 'B76', 'A30')   # prefixes of ICAO designators
QUAD = ('B74', 'A38', 'A34')


def type_class(t):
    t = (t or '').upper()
    if t.startswith(QUAD):
        return 'quad'
    if t.startswith(WIDE_TWIN):
        return 'widebody_twin'
    if t[:3] in ('B73', 'B38', 'B39', 'A31', 'A32', 'A20', 'A21', 'A19', 'B75', 'E19', 'E29', 'E75', 'E17', 'BCS', 'C91'):
        return 'narrowbody'
    return 'other'


def snapshot_aircraft(snap, min_alt_ft=20000):
    """List of dicts with hex, lat, lon, alt (ft), t (type), position time (UNIX)."""
    now = snap['now']
    out = []
    for a in snap.get('aircraft', []):
        if 'lat' not in a or 'lon' not in a:
            continue
        alt = a.get('alt_baro')
        if not isinstance(alt, (int, float)) or alt < min_alt_ft or alt > 60000:
            continue
        out.append(dict(hex=a['hex'].lstrip('~'), tisb=a['hex'].startswith('~'), lat=a['lat'], lon=a['lon'], alt=alt,
                        t=a.get('t'), flight=(a.get('flight') or '').strip(), tpos=now - a.get('seen_pos', 0)))
    return out


class Trace:
    def __init__(self, js):
        self.hex = js.get('icao') or js.get('hex')
        self.t_type = js.get('t')
        self.desc = js.get('desc')
        rows = js['trace']
        t0 = js['timestamp']
        tt, la, lo, ab, ag, gs, tr = [], [], [], [], [], [], []
        for r in rows:
            if r[1] is None or r[2] is None:
                continue
            tt.append(t0 + r[0]); la.append(r[1]); lo.append(r[2])
            ab.append(r[3] if isinstance(r[3], (int, float)) else np.nan)
            g = r[10] if len(r) > 10 else (r[8].get('alt_geom') if len(r) > 8 and isinstance(r[8], dict) else None)
            ag.append(g if isinstance(g, (int, float)) else np.nan)
            gs.append(r[4] if isinstance(r[4], (int, float)) else np.nan)
            tr.append(r[5] if isinstance(r[5], (int, float)) else np.nan)
        self.t = np.array(tt); self.lat = np.array(la); self.lon = np.array(lo)
        self.alt_baro = np.array(ab, float); self.alt_geom = np.array(ag, float)
        self.gs = np.array(gs, float); self.track = np.array(tr, float)
        o = np.argsort(self.t)
        for k in ('t', 'lat', 'lon', 'alt_baro', 'alt_geom', 'gs', 'track'):
            setattr(self, k, getattr(self, k)[o])

    def at(self, t, max_gap=60.0):
        """Interpolated state at UNIX time t: dict(lat, lon, alt_baro_ft, alt_geom_ft, gs, track, gap) or None.
        Linear between bracketing points if both within max_gap; else dead reckoning from the nearest point."""
        if len(self.t) == 0:
            return None
        i = np.searchsorted(self.t, t)
        lo_ok = i > 0 and t - self.t[i - 1] <= max_gap
        hi_ok = i < len(self.t) and self.t[i] - t <= max_gap
        if lo_ok and hi_ok and self.t[i] > self.t[i - 1]:
            j0, j1 = i - 1, i
            w = (t - self.t[j0]) / (self.t[j1] - self.t[j0])
            dlon = (self.lon[j1] - self.lon[j0] + 540) % 360 - 180
            lat = self.lat[j0] + w * (self.lat[j1] - self.lat[j0])
            lon = (self.lon[j0] + w * dlon + 540) % 360 - 180
            ab = self.alt_baro[j0] + w * (self.alt_baro[j1] - self.alt_baro[j0])
            ag = self.alt_geom[j0] + w * (self.alt_geom[j1] - self.alt_geom[j0])
            trk = self.track[j0] if np.isfinite(self.track[j0]) else self.track[j1]
            return dict(lat=float(lat), lon=float(lon), alt_baro=float(ab), alt_geom=float(ag), gs=float(self.gs[j0]),
                        track=float(trk), gap=float(max(t - self.t[j0], self.t[j1] - t)), mode='interp')
        cands = [j for j, ok in ((i - 1, lo_ok), (i, hi_ok)) if ok]
        if not cands:
            return None
        j = min(cands, key=lambda j: abs(self.t[j] - t))
        if not (np.isfinite(self.gs[j]) and np.isfinite(self.track[j])):
            return None
        dt = t - self.t[j]
        la, lo = gc_dest(self.lat[j], self.lon[j], self.track[j], self.gs[j] * 1.852 / 3600 * dt)
        return dict(lat=float(la), lon=float(lo), alt_baro=float(self.alt_baro[j]), alt_geom=float(self.alt_geom[j]),
                    gs=float(self.gs[j]), track=float(self.track[j]), gap=float(abs(dt)), mode='dr')
