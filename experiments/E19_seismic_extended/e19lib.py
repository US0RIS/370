"""E19 shared code: 7th arc (20-42 S), station geometry, travel times, band-passed STA/LTA envelopes on 1-s bins,
per-station standardisation, and the frozen stack statistic.  Times are seconds relative to DAY0 = 2014-03-08T00:00:00 UTC.

TIMING GUARDS (E04 lesson: a 19:19-vs-00:19 epoch bug once produced a spurious p = 0.004):
  * the arc is computed at t = 86400 + 19*60 + 37 s after 2014-03-07T00:00 (= 00:19:37 UTC on 8 Mar), the E06 epoch, and
    asserted against E06 arc_7th.csv within 0.01 deg of longitude where they overlap;
  * every trace's start time is used as read (no re-alignment); envelope bins carry absolute times;
  * positive-control earthquakes (controls_run.py) check predicted vs observed T-phase arrival times end to end."""
import os, sys, numpy as np
from obspy import read, UTCDateTime
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + "/../..")
sys.path.insert(0, HERE)
from stations import STATIONS, sid
CACHE = f"{ROOT}/data/cache/seismic_e19"
DAY0 = UTCDateTime(2014, 3, 8)
C_W = 1.48          # km/s, ocean sound speed (SOFAR) for the water leg
V_LAND = 6.0        # km/s, converted-P speed for the land leg at the station end
STA_S, LTA_S = 20, 300
BAND = (3.0, 8.0)
BAND_ALT = (1.5, 4.5)   # exploratory only
DUR = 40.0          # s, allowed signal duration after the latest predicted onset
def TOL(tt): return 0.02 * tt + 20.0

def arc(lat_lo=-42.0, lat_hi=-20.0, step=0.25):
    fn = f"{HERE}/arc_7th_20_42.csv"
    if os.path.exists(fn): return np.loadtxt(fn, delimiter=",", skiprows=1)
    sys.path.insert(0, ROOT + "/src"); cwd = os.getcwd(); os.chdir(ROOT)
    from satcom import bto_model, geodetic_to_ecef
    from data_io import load_atsb_ephemeris
    eph = load_atsb_ephemeris(); os.chdir(cwd)
    t = 86400 + 19 * 60 + 37   # 00:19:37 UTC 8 Mar, seconds after 7 Mar 00:00 (E06 convention)
    assert 0 < t - 86400 < 3600, "arc epoch must be 00:19:37 on 8 March"
    out = []
    for la in np.arange(lat_lo, lat_hi + 1e-9, step):
        lo = np.linspace(75, 115, 40001); b = bto_model(t, geodetic_to_ecef(np.full_like(lo, la), lo, 0.0), eph, -495679.0)
        k = np.argmin(abs(b - 18400)); assert abs(b[k] - 18400) < 5 and 0 < k < len(lo) - 1; out.append((la, lo[k]))
    a = np.array(out)
    ref = np.loadtxt(f"{ROOT}/experiments/E06_imos_hydroacoustics/arc_7th.csv", delimiter=",", skiprows=1)
    for la, lo in ref:
        j = np.argmin(abs(a[:, 0] - la))
        if abs(a[j, 0] - la) < 1e-6: assert abs(a[j, 1] - lo) < 0.01, (la, lo, a[j])
    np.savetxt(fn, a, delimiter=",", header="lat,lon", comments="", fmt="%.4f"); return a

def sta_coords():
    import pandas as pd
    g = pd.read_csv(f"{HERE}/geometry_stations.csv")
    return {f"{r.net}.{r.sta}": (r.lat, r.lon) for r in g.itertuples()}

def gc_points(a, b, n=600):
    la1, lo1, la2, lo2 = map(np.radians, (*a, *b))
    p1 = np.array([np.cos(la1) * np.cos(lo1), np.cos(la1) * np.sin(lo1), np.sin(la1)])
    p2 = np.array([np.cos(la2) * np.cos(lo2), np.cos(la2) * np.sin(lo2), np.sin(la2)])
    w = np.arccos(np.clip(p1 @ p2, -1, 1)); f = np.linspace(0, 1, n)[:, None]
    p = (np.sin((1 - f) * w) * p1 + np.sin(f * w) * p2) / np.sin(w)
    return np.degrees(np.arctan2(p[:, 2], np.hypot(p[:, 0], p[:, 1]))), np.degrees(np.arctan2(p[:, 1], p[:, 0])), 6371.0 * w

_LAND = None
def path(src, dst, end_km=150.0):
    """range km, land fraction (excluding last end_km), land leg at the station end (km)."""
    global _LAND
    import shapely, cartopy.io.shapereader as shp
    from shapely.ops import unary_union
    if _LAND is None:
        _LAND = unary_union(list(shp.Reader(shp.natural_earth(resolution="50m", category="physical", name="land")).geometries())); shapely.prepare(_LAND)
    la, lo, r = gc_points(src, dst); s = np.linspace(0, r, len(la)); ins = shapely.contains_xy(_LAND, lo, la)
    keep = s < r - end_km; wet = np.where(~ins)[0]
    return r, float(ins[keep].mean()) if keep.any() else 0.0, float(r - s[wet[-1]]) if len(wet) else float(r)

def travel_time(r_km, leg_km):
    return (r_km - leg_km) / C_W + leg_km / V_LAND

def geometry_table(A=None):
    """per station: TT (s), range, landfrac, leg for each arc point; cached."""
    fn = f"{HERE}/tt_table.npz"
    if os.path.exists(fn):
        z = np.load(fn, allow_pickle=True); return z["arc"], z["keys"].tolist(), z["R"], z["LF"], z["LEG"], z["TT"]
    A = arc() if A is None else A; xy = sta_coords(); keys = [sid(s) for s in STATIONS]
    R = np.zeros((len(keys), len(A))); LF = R.copy(); LEG = R.copy()
    for i, k in enumerate(keys):
        p = xy[".".join(k.split(".")[:2])]
        for j, (la, lo) in enumerate(A): R[i, j], LF[i, j], LEG[i, j] = path((la, lo), p)
    TT = travel_time(R, LEG)
    np.savez(fn, arc=A, keys=np.array(keys), R=R, LF=LF, LEG=LEG, TT=TT); return A, keys, R, LF, LEG, TT

def fix_sr(st):
    """some S1 records carry sampling rates like 99.99999237 (float32 header); round when within 1e-5 relative."""
    for tr in st:
        r = round(tr.stats.sampling_rate)
        if r > 0 and abs(tr.stats.sampling_rate - r) / r < 1e-5: tr.stats.sampling_rate = float(r)
    return st

def envelope(st, band=BAND):
    """1-s mean power in band; returns (t_abs_rel_DAY0 [s], power) with NaN in gaps (any masked sample in the bin)."""
    out_t, out_e = [], []
    for tr in st.split():
        if tr.stats.npts < 60 * tr.stats.sampling_rate: continue
        tr = tr.copy(); tr.data = tr.data.astype(float); tr.detrend("demean"); tr.taper(max_percentage=None, max_length=5.0)
        tr.filter("bandpass", freqmin=band[0], freqmax=band[1], corners=4, zerophase=True)
        sr = tr.stats.sampling_rate; n = int(round(sr))
        x = tr.data ** 2; m = len(x) // n; e = x[:m * n].reshape(m, n).mean(1)
        e[:5] = np.nan; e[-5:] = np.nan                       # taper/filter edges
        out_t.append((tr.stats.starttime - DAY0) + np.arange(m) + 0.5); out_e.append(e)
    if not out_t: return np.array([]), np.array([])
    return np.concatenate(out_t), np.concatenate(out_e)

def regrid(t, e, t0=-86400, t1=2 * 86400):
    """place envelope on a uniform 1-s grid starting at t0 (bin centre t0+0.5)."""
    g = np.full(int(t1 - t0), np.nan); k = np.floor(t - t0).astype(int); ok = (k >= 0) & (k < len(g)); g[k[ok]] = e[ok]; return g

def stalta(e, sta=STA_S, lta=LTA_S):
    """trailing STA/LTA on the 1-s power series (both windows end at the current bin).  NaN bins (gaps) are skipped;
    the ratio is NaN unless >= 50 % of the STA bins and >= 50 % of the LTA bins are valid."""
    ok = np.isfinite(e); x = np.where(ok, e, 0.0)
    cs = np.cumsum(np.r_[0, x]); cn = np.cumsum(np.r_[0, ok.astype(float)])
    n = len(e); r = np.full(n, np.nan)
    i = np.arange(lta - 1, n)
    ns = cn[i + 1] - cn[i + 1 - sta]; nl = cn[i + 1] - cn[i + 1 - lta]
    s = (cs[i + 1] - cs[i + 1 - sta]) / np.maximum(ns, 1); l = (cs[i + 1] - cs[i + 1 - lta]) / np.maximum(nl, 1)
    v = s / np.maximum(l, 1e-30); v[(ns < sta / 2) | (nl < lta / 2)] = np.nan; r[i] = v
    return r

def day_files(key):
    return [f"{CACHE}/wf/{key}.{d}.mseed" for d in ("20140307", "20140308", "20140309")]

def series(key, band=BAND, inject=None):
    """3-day log STA/LTA series on the grid -86400..172800 s (rel. DAY0).  inject(trace)->None may modify raw traces."""
    from obspy import Stream
    st = Stream()
    for f in day_files(key):
        if os.path.exists(f): st += read(f)
    if len(st) == 0: return None
    fix_sr(st); st.merge(method=1, fill_value=None)
    if inject is not None: inject(st)
    t, e = envelope(st, band)
    g = regrid(t, e)
    return np.log(stalta(g))

T_GRID0 = -86400.0   # time of bin 0 (left edge)
def idx(t): return np.floor(np.asarray(t) - T_GRID0).astype(int)

def power_series(key, band=BAND):
    """cached 3-day 1-s band power on the grid (bin 0 = -86400 s rel. DAY0); None if no data."""
    fn = f"{CACHE}/series/{key}_{band[0]}-{band[1]}.npy"
    if os.path.exists(fn): return np.load(fn)
    from obspy import Stream
    st = Stream()
    for f in day_files(key):
        if os.path.exists(f): st += read(f)
    if len(st) == 0: return None
    fix_sr(st); st.merge(method=1, fill_value=None)
    t, e = envelope(st, band); g = regrid(t, e).astype(np.float64)
    os.makedirs(os.path.dirname(fn), exist_ok=True); np.save(fn, g); return g

def available(tier=None, band=BAND):
    out = []
    for s in STATIONS:
        if tier and s[4] not in tier: continue
        if all(os.path.exists(f) for f in day_files(sid(s))[1:2]): out.append(sid(s))
    return out

from scipy.ndimage import maximum_filter1d
def fwd_max(x, w):
    """M[i] = max(x[i : i+w]) ignoring NaN (NaN only if all NaN)."""
    w = int(w); y = np.where(np.isfinite(x), x, -np.inf)
    m = maximum_filter1d(y, size=w, origin=-(w // 2), mode="constant", cval=-np.inf)
    m[np.isneginf(m)] = np.nan; return m

CTL_MASK = None
def ctl_mask(n=3 * 86400, w=0):
    """bins on 7 and 9 March only (excludes all of 8 March), allowing the window w to fit."""
    t = T_GRID0 + np.arange(n); return ((t >= -86400 + LTA_S) & (t < -w)) | ((t >= 86400) & (t < 2 * 86400 - w))

_NORM = {}
def wq(w): return int(10 * round(w / 10.0))
def norm_stats(key, w, band=BAND, logr=None):
    """median, robust sigma (1.4826 MAD), 99th percentile of the window-max log STA/LTA on 7+9 Mar for window w (s)."""
    k = (key, wq(w), band)
    if k not in _NORM:
        if logr is None: logr = np.log(stalta(power_series(key, band)))
        M = fwd_max(logr, wq(w)); v = M[ctl_mask(len(M), wq(w)) & np.isfinite(M)]
        med = np.median(v); _NORM[k] = (med, 1.4826 * np.median(abs(v - med)), np.quantile(v, 0.99), len(v))
    return _NORM[k]
