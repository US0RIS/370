"""E04: Blind T-phase stack for an ocean impact on the 7th arc, island seismometers (II.COCO, G.AIS, II.DGAR).
Detection statistic: max over (arc latitude, origin time) of summed log STA/LTA in predicted hydroacoustic windows.
Null: the same statistic with the whole origin-time grid shifted by random offsets across 8 March (look-elsewhere
corrected, empirical). Synthetic injections calibrate sensitivity (in station-SNR units)."""
import sys, json; sys.path.insert(0, 'src')
import numpy as np
from obspy import read, UTCDateTime
from satcom import *
from data_io import load_atsb_ephemeris
eph = load_atsb_ephemeris()
STA = {'COCO': ('data/raw/seismic/II.COCO.10.BHZ.20140308.mseed', -12.1901, 96.8349, (3, 12)),
       'AIS': ('data/raw/seismic/G.AIS.00.BHZ.20140308.mseed', -37.7964, 77.5694, (3, 8)),
       'DGAR': ('data/raw/seismic/DGAR_20140308.mseed', -7.4121, 72.4525, (3, 8))}
DAY0 = UTCDateTime(2014, 3, 8)
def envelope_stalta(tr, band, sta=20, lta=300, dec=1.0):
    tr = tr.copy(); tr.detrend('demean'); tr.taper(0.01); tr.filter('bandpass', freqmin=band[0], freqmax=band[1], corners=4, zerophase=True)
    x = tr.data.astype(float) ** 2; sr = tr.stats.sampling_rate
    n = int(sr * dec); m = len(x) // n; e = x[:m * n].reshape(m, n).mean(1)  # 1-s mean power
    cs = np.cumsum(np.r_[0, e]); s = (cs[sta:] - cs[:-sta]) / sta; l = (cs[lta:] - cs[:-lta]) / lta
    r = np.full(m, np.nan); r[lta - 1:] = s[lta - sta:] / l   # STA ending at i vs LTA ending at i
    t = (tr.stats.starttime - DAY0) + np.arange(m) * dec
    return t, r
series = {}
for k, (fn, la, lo, band) in STA.items():
    st = read(fn).select(component='Z'); st.merge(fill_value=0); tr = st[0]
    series[k] = envelope_stalta(tr, band)
    print(k, tr.stats.starttime, tr.stats.endtime, 'median STA/LTA', np.nanmedian(series[k][1]))
# 7th arc at sea level for BTO 18,400 us at 00:19:30
t719 = 86400 + 0 * 3600 + 19 * 60 + 30   # 00:19:30 on 8 March (bug fixed: was 19*3600)
lats = np.arange(-40, -19.9, 0.25); lons = []
for la in lats:
    lo = np.linspace(80, 115, 35001); b = bto_model(t719, geodetic_to_ecef(np.full_like(lo, la), lo, 0.0), eph, -495679.0)
    k_ = np.argmin(abs(b - 18400)); assert abs(b[k_] - 18400) < 5 and 0 < k_ < len(lo) - 1, (la, lo[k_], b[k_]); lons.append(lo[k_])
lons = np.array(lons)
def gcd(a, b, c, d):
    p1, p2 = np.radians(a), np.radians(c); dl = np.radians(d - b)
    return 6371.0 * np.arccos(np.clip(np.sin(p1) * np.sin(p2) + np.cos(p1) * np.cos(p2) * np.cos(dl), -1, 1))
TT = {k: gcd(lats, lons, v[1], v[2]) / 1.485 for k, v in STA.items()}   # SOFAR travel time (s)
T0S = np.arange(19 * 60 + 30, 35 * 60, 10.0)  # origin times after 00:00 (s), 00:19:30-00:35
def stat(offset, stations, inject=None):
    best = -np.inf; arg = None
    for k in stations:
        pass
    S = np.zeros((len(lats), len(T0S)))
    for k in stations:
        t, r = series[k]; rr = r.copy()
        if inject is not None:
            la_i, t0_i, amp = inject; j = np.argmin(abs(lats - la_i))
            ta = t0_i + TT[k][j] + offset; m = (t >= ta) & (t < ta + 40); rr[m] = rr[m] * amp
        for i in range(len(lats)):
            ta = T0S + offset + TT[k][i]; tol = 0.02 * TT[k][i] + 20
            lo_i = np.searchsorted(t, ta - tol); hi_i = np.searchsorted(t, ta + tol + 40)
            S[i] += np.log(np.array([np.nanmax(rr[a:b]) if b > a else np.nan for a, b in zip(lo_i, hi_i)]))
    k = np.nanargmax(S); return S.flat[k], lats[k // len(T0S)], T0S[k % len(T0S)]
results = {}
for stations in (['COCO', 'AIS'], ['COCO', 'AIS', 'DGAR'], ['COCO'], ['AIS']):
    real = stat(0, stations)
    rng = np.random.default_rng(1)
    # null offsets: whole-day for COCO/AIS; DGAR only covers 00:10-02:10 -> restrict offsets when included
    hi = 7200 - 3000 if 'DGAR' in stations else 86400 - 3 * 3600
    lo = 600 if 'DGAR' in stations else -0
    offs = rng.uniform(lo, hi, 300); offs = offs[np.abs(offs) > 1200]
    null = np.array([stat(o, stations)[0] for o in offs])
    p = (np.sum(null >= real[0]) + 1) / (len(null) + 1)
    # sensitivity: inject multiplicative STA/LTA boost at random arc lat/time, find amp giving 90% detection at p<0.05
    thr = np.quantile(null, 0.95); sens = {}
    for amp in [2, 3, 5, 8, 12]:
        hits = 0
        for j in range(30):
            la_i = rng.uniform(-39, -21); t0_i = rng.uniform(20 * 60, 34 * 60); o = rng.choice(offs)
            hits += stat(o, stations, (la_i, t0_i, amp))[0] >= thr
        sens[amp] = hits / 30
    results['+'.join(stations)] = dict(real_stat=float(real[0]), real_lat=float(real[1]), real_t0_s=float(real[2]),
                                       p_value=float(p), n_null=int(len(null)), null95=float(thr), injection_recovery=sens)
    print(stations, results['+'.join(stations)], flush=True)
json.dump(results, open('experiments/E04_tphase_scan/results.json', 'w'), indent=1)
