"""Track-to-pixel matcher: find the pixel at which a swath imager saw an aircraft (exact line-of-sight parallax)."""
import numpy as np
from .geo import apparent_ground_point, gc_dist_km, gc_bearing
from .adsb import FT


def aircraft_height_m(st):
    h = st['alt_geom'] if np.isfinite(st.get('alt_geom', np.nan)) else st['alt_baro']
    return float(h) * FT


def solve(gran, trace, t_guess, n_iter=5, max_gap=60.0, dt_shift=0.0):
    """Iterate: aircraft state at t -> apparent ground point (LOS to ellipsoid) -> nearest pixel -> its scan time.
    dt_shift (s) evaluates the aircraft at t + dt_shift instead (time-shifted negative control), keeping the
    pixel-time solution self-consistent for the shifted position.
    Returns dict or None (no trace data within max_gap)."""
    t = t_guess
    row = None
    for k in range(n_iter):
        st = trace.at(t + dt_shift, max_gap)
        if st is None or not np.isfinite(st['alt_baro']):
            return None
        h = aircraft_height_m(st)
        if row is None:
            row, col, _ = gran.nearest(st['lat'], st['lon'])
        S = gran.sat_pos(row)
        la, lo = apparent_ground_point(S, st['lat'], st['lon'], h)
        row, col, dpx = gran.nearest(la, lo)
        t_new = gran.pixel_time(row, col)
        conv = abs(t_new - t) < 0.05
        t = t_new
        if conv:
            break
    st = trace.at(t + dt_shift, max_gap)
    h = aircraft_height_m(st)
    la, lo = apparent_ground_point(gran.sat_pos(row), st['lat'], st['lon'], h)
    row, col, dpx = gran.nearest(la, lo)
    shift_km = float(gc_dist_km(st['lat'], st['lon'], la, lo))
    shift_brg = float(gc_bearing(st['lat'], st['lon'], la, lo)) if shift_km > 1e-3 else np.nan
    return dict(t=t, row=int(row), col=int(col), pix_dist_km=dpx, app_lat=float(la), app_lon=float(lo),
                true_lat=st['lat'], true_lon=st['lon'], h_m=h, alt_baro=st['alt_baro'], gs=st['gs'],
                track=st['track'], gap=st['gap'], mode=st['mode'], shift_km=shift_km, shift_brg=shift_brg,
                converged=bool(conv))
