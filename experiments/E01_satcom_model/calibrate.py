"""E01: reproduce BTO/BFO calibration at KLIA (positive control) and validate on the ADS-B-tracked climb/cruise."""
import sys; sys.path.insert(0, 'src')
import numpy as np, pandas as pd
from satcom import *
from data_io import *

su = load_su_log(); eph = load_atsb_ephemeris(); eph2 = load_sgp4_ephemeris()
tafc, fafc = load_afc_table()
r_gate = geodetic_to_ecef(*KLIA_GATE_C1)

pre = su[(su.t < 16*3600 + 41*60) & su.ctype.str.contains('R-Channel') & su.bto.notna()]
# ATSB used the R-channel bursts 16:00-16:30 (log-on/user data)
pre = pre[pre.t <= 16*3600 + 30*60 + 0]
# Ephemeris table starts 16:30; use SGP4 ephemeris (validated to ~2 km) before 16:30
pred = bto_model(pre.t.values, r_gate, eph2, 0.0)
bias = pre.bto.values - pred
print(f"BTO calibration at gate C1: n={len(pre)}  bias mean={bias.mean():.0f} us  sd={bias.std(ddof=1):.1f} us  (ATSB: -495679)")
BTO_BIAS = bias.mean(); BTO_SD = bias.std(ddof=1)

# BFO bias: stationary aircraft -> BFO = up-Doppler(sat motion) + (dfsat+AFC) + bias
afc_pre = np.interp(pre.t.values, tafc, fafc)   # NB: extrapolated flat before 16:30 (table starts 16:30)
v0 = np.zeros((len(pre), 3))
up = bfo_up_and_comp(pre.t.values, np.repeat(r_gate[None], len(pre), 0), v0, v0, eph2)
down = -F_DOWN / C * range_rate_ges(pre.t.values, eph2)
bb = pre.bfo.values - up - down - afc_pre
late = pre.t.values >= 16*3600 + 27*60
print(f"BFO bias (all pre-takeoff): mean={bb.mean():.1f} Hz sd={bb.std(ddof=1):.1f};  16:27-16:30 only: {bb[late].mean():.1f} Hz (ATSB: 150 Hz)")
BFO_BIAS = bb[late].mean()

# Validation: in-flight R-channel bursts 16:42-17:07 vs ADS-B state
ad = load_adsb().dropna(subset=['lat', 'lon', 'alt', 'course', 'sog'])
fl = su[(su.t > 16*3600 + 42*60) & (su.t < 17*3600 + 8*60) & su.ctype.str.contains('R-Channel') & su.bto.notna()]
rows = []
for _, r in fl.iterrows():
    j = np.argmin(abs(ad.t.values - r.t)); a = ad.iloc[j]
    if abs(a.t - r.t) > 60: continue
    # dead-reckon from nearest ADS-B fix
    dt = r.t - a.t; gs = a.sog * 0.514444; tr = np.radians(a.course)
    lat = a.lat + gs * dt * np.cos(tr) / 111195; lon = a.lon + gs * dt * np.sin(tr) / (111195 * np.cos(np.radians(a.lat)))
    vs = 0.0 if a.alt >= 34900 else 2000 * 0.00508  # ~2000 ft/min climb below cruise (approx)
    ra, va, vh = aircraft_state(lat, lon, a.alt * 0.3048, a.course, gs, vs)
    bto_p = bto_model(r.t, ra, eph2 if r.t < 16.5*3600 else eph, BTO_BIAS)
    bfo_p = bfo_up_and_comp(r.t, ra, va, vh, eph2 if r.t < 16.5*3600 else eph) + np.interp(r.t, tafc, fafc) + BFO_BIAS - F_DOWN / C * range_rate_ges(r.t, eph2 if r.t < 16.5*3600 else eph)
    if np.isnan(r.bfo): continue
    rows.append((r.time, r.su[:30], a.alt, round(dt), r.bto, round(float(bto_p)), round(float(r.bto - bto_p)), r.bfo, round(float(bfo_p), 1), round(float(r.bfo - bfo_p), 1)))
v = pd.DataFrame(rows, columns=['time', 'su', 'alt_ft', 'dt_adsb_s', 'BTO', 'BTO_pred', 'BTO_res', 'BFO', 'BFO_pred', 'BFO_res'])
print(v.to_string())
print(f"in-flight residuals: BTO mean {v.BTO_res.mean():.0f} sd {v.BTO_res.std():.0f} us; BFO mean {v.BFO_res.mean():.1f} sd {v.BFO_res.std():.1f} Hz")
np.save('experiments/E01_satcom_model/calibration.npy', dict(BTO_BIAS=BTO_BIAS, BTO_SD=BTO_SD, BFO_BIAS=BFO_BIAS))
