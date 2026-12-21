import sys, json; sys.path.insert(0, 'src')
import numpy as np
from obspy import read, UTCDateTime
from satcom import *; from data_io import load_atsb_ephemeris
eph = load_atsb_ephemeris(); DAY0 = UTCDateTime(2014, 3, 8)
C = 'data/cache/seismic/'
STA = {'COCO': ('data/raw/seismic/II.COCO.10.BHZ.20140308.mseed', -12.1901, 96.8349, (3, 8)),
       'AIS': ('data/raw/seismic/G.AIS.00.BHZ.20140308.mseed', -37.7964, 77.5694, (3, 8)),
       'XMIS': (C + 'AU.XMIS.BHZ.20140308.mseed', -10.4807, 105.652, (3, 8)),
       'RODM': (C + 'G.RODM.BHZ.20140308.mseed', -19.6962, 63.4413, (3, 8)),
       'RER': (C + 'G.RER.BHZ.20140308.mseed', -21.1712, 55.7399, (3, 8)),
       'AUBUS': (C + 'S1.AUBUS.BHZ.20140308.mseed', -33.6601, 115.3828, (1.5, 4.5)),
       'AUALB': (C + 'S1.AUALB.BHZ.20140308.mseed', -34.9995, 117.9046, (1.5, 4.5)),
       'GIRL': (C + 'AU.GIRL.BHZ.20140308.mseed', -22.643, 114.234, (3, 8))}
def env_stalta(tr, band, sta=20, lta=300):
    tr = tr.copy(); tr.detrend('demean'); tr.taper(0.01); tr.filter('bandpass', freqmin=band[0], freqmax=band[1], corners=4, zerophase=True)
    x = tr.data.astype(float) ** 2; n = int(tr.stats.sampling_rate); m = len(x) // n; e = x[:m * n].reshape(m, n).mean(1)
    cs = np.cumsum(np.r_[0, e]); s = (cs[sta:] - cs[:-sta]) / sta; l = (cs[lta:] - cs[:-lta]) / lta
    r = np.full(m, np.nan); r[lta - 1:] = s[lta - sta:] / np.maximum(l, 1e-30); return (tr.stats.starttime - DAY0) + np.arange(m), r
series = {}
for k, (fn, la, lo, band) in STA.items():
    st = read(fn); st.merge(fill_value=0); series[k] = env_stalta(st[0], band); print(k, st[0].stats.starttime, st[0].stats.sampling_rate, flush=True)
t719 = 86400 + 19 * 60 + 30
lats = np.arange(-40, -19.9, 0.25); lons = []
for la in lats:
    L = np.linspace(80, 115, 35001); b = bto_model(t719, geodetic_to_ecef(np.full_like(L, la), L, 0.0), eph, -495679.0)
    k_ = np.argmin(abs(b - 18400)); assert abs(b[k_] - 18400) < 5 and 0 < k_ < len(L) - 1; lons.append(L[k_])
lons = np.array(lons)
def gcd(a, b, c, d):
    p1, p2 = np.radians(a), np.radians(c); dl = np.radians(d - b)
    return 6371.0 * np.arccos(np.clip(np.sin(p1) * np.sin(p2) + np.cos(p1) * np.cos(p2) * np.cos(dl), -1, 1))
TT = {k: gcd(lats, lons, v[1], v[2]) / 1.485 for k, v in STA.items()}
T0S = np.arange(19 * 60 + 30, 35 * 60, 10.0)
def stat(offset, stations):
    S = np.zeros((len(lats), len(T0S)))
    for k in stations:
        t, r = series[k]
        for i in range(len(lats)):
            ta = T0S + offset + TT[k][i]; tol = 0.02 * TT[k][i] + 20
            a = np.searchsorted(t, ta - tol); b = np.searchsorted(t, ta + tol + 40)
            S[i] += np.log(np.array([np.nanmax(r[x:y]) if y > x else 1.0 for x, y in zip(a, b)]))
    k = np.nanargmax(S); return float(S.flat[k]), float(lats[k // len(T0S)]), float(T0S[k % len(T0S)])
rng = np.random.default_rng(2026); offs = rng.uniform(-0, 86400 - 4 * 3600, 400); offs = offs[np.abs(offs) > 1200][:300]
res = {}
sets = {'PRIMARY_all8': list(STA)} | {f'LOO_minus_{s}': [x for x in STA if x != s] for s in STA}
for name, ss in sets.items():
    real = stat(0, ss); null = np.array([stat(o, ss)[0] for o in offs])
    res[name] = dict(stat=real[0], lat=real[1], t0_s=real[2], p=float((np.sum(null >= real[0]) + 1) / (len(null) + 1)), null99=float(np.quantile(null, 0.99)))
    print(name, res[name], flush=True)
    if name == 'PRIMARY_all8':
        print('TRAVEL TIMES at best lat (s):', {k: round(float(TT[k][np.argmin(abs(lats - real[1]))])) for k in STA})
json.dump(res, open('experiments/E04b_tphase_extended/results.json', 'w'), indent=1)
