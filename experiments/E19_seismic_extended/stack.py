"""Frozen E19 detector (see FREEZE.md).

For station k and arc point j (7th arc, 42-20 S, 0.25 deg) with an open-water path (land fraction < 2 % excluding the last
150 km), the predicted T onset for origin t0 is t0 + TT_kj, TT = (range - land leg)/1.48 km/s + land leg/6.0 km/s.
Per station: 3-8 Hz band power on 1-s bins, trailing STA 20 s / LTA 300 s, log ratio; window max over
[onset - TOL, onset + TOL + 40 s], TOL = 2 % TT + 20 s; standardised with the median and 1.4826*MAD of the same window-max
statistic on 7 and 9 March (all hours); clipped below at 0; missing data contribute 0.
Stack S(j, t0) = sum_k clip(z_kj(t0), 0).  Test statistics:
  S_IMPACT  = max over j and t0 in 00:19:30-00:40:00 (10 s steps)
  S_SINKING = max over j and t0 in 00:20:00-01:40:00 (10 s steps)  (single implosion / sinking transient)"""
import numpy as np
from e19lib import *

T0_ALL = np.arange(1170.0, 6000.0 + 1, 10.0)
IMPACT_MASK = T0_ALL <= 2400.0
SINK_MASK = T0_ALL >= 1200.0
PRIMARY = ["II.COCO.10.BHZ", "AU.XMIS..BHZ", "G.AIS.00.BHZ", "G.PAF.00.BHZ", "G.CRZF.10.BHZ", "G.RODM.00.BHZ", "AU.GIRL..BHZ",
           "AU.MTKN.00.SHZ", "AU.CARL.00.SHZ", "S1.AUMAZ..HHZ", "AU.MUN..BHZ", "S1.AUBUS..HHZ", "AU.RKGY..SHZ", "S1.AUALB..HHZ",
           "GE.UGM..BHZ", "II.KAPI.00.BHZ"]                          # tier A with data (station_availability.csv)
SECONDARY = PRIMARY + ["II.DGAR.00.BHZ", "G.RER.00.BHZ", "AU.MAW..BHZ", "IU.CASY.00.BHZ", "II.PALK.10.BHZ", "II.MSEY.00.BHZ",
                       "IN.MNC..HHZ", "IU.NWAO.00.BHZ"]             # + tier B with data (exploratory)

A, KEYS, R, LF, LEG, TT = geometry_table()
assert A.shape[0] == 89 and abs(A[0, 0] + 42) < 1e-6 and abs(A[-1, 0] + 20) < 1e-6
OPEN = LF < 0.02
TOLS = TOL(TT); WIN = np.vectorize(wq)(2 * TOLS + DUR)

class Station:
    def __init__(self, key, band=BAND, power=None):
        self.key = key; self.i = KEYS.index(key); self.band = band
        self.power = power_series(key, band) if power is None else power
        self.logr = np.log(stalta(self.power))
        self.norm = {}
        for j in range(len(A)):
            if OPEN[self.i, j]:
                w = WIN[self.i, j]
                if w not in self.norm: self.norm[w] = norm_stats(key, w, band, logr=self.logr)[:2]
    def zc(self, j, logr=None, lo=0, hi=None):
        """clipped standardised window-max series for arc point j (full grid, or slice [lo, hi) of it)."""
        w = WIN[self.i, j]; med, sig = self.norm[w]
        x = self.logr if logr is None else logr
        m = fwd_max(x[lo:hi], w); z = (m - med) / sig
        return np.where(np.isfinite(z), np.clip(z, 0, None), 0.0)

def stack(stations, offsets, logr_over=None, lo=0, hi=None):
    """S[n_off, n_lat, n_t0] for whole-grid time offsets (s).  logr_over: {key: modified logr slice} for injections."""
    offsets = np.atleast_1d(np.asarray(offsets, float))
    S = np.zeros((len(offsets), len(A), len(T0_ALL)), np.float32)
    for st in stations:
        for j in range(len(A)):
            if not OPEN[st.i, j]: continue
            x = st.logr if (logr_over is None or st.key not in logr_over) else logr_over[st.key]
            z = st.zc(j, logr=x, lo=lo, hi=hi)
            start = T0_ALL[None, :] + offsets[:, None] + TT[st.i, j] - TOLS[st.i, j]
            ix = idx(start) - lo
            ok = (ix >= 0) & (ix < len(z))
            S[:, j, :] += np.where(ok, z[np.clip(ix, 0, len(z) - 1)], 0.0)
    return S

def summarize(S):
    """per offset: (S_IMPACT, lat, t0), (S_SINKING, lat, t0)."""
    out = []
    for m in (IMPACT_MASK, SINK_MASK):
        X = S[:, :, m]; flat = X.reshape(len(S), -1); k = flat.argmax(1)
        out.append((flat.max(1), A[k // X.shape[2], 0], T0_ALL[m][k % X.shape[2]]))
    return out

def null_offsets(n=1000, seed=2026, tt_max=4200.0):
    """uniform integer offsets with the shifted search span [1170+off, 6000+off+tt_max+200] inside the 3-day record
    (after the first LTA) and not overlapping 8 Mar 00:00-03:00 (|off| rule below)."""
    rng = np.random.default_rng(seed); out = []
    lo = -86400 + LTA_S + 50 - 1170 + 400; hi = 2 * 86400 - 6000 - tt_max - 250
    while len(out) < n:
        o = float(rng.integers(lo, hi))
        if -(6000 + tt_max + 200) < o < 10800: continue
        out.append(o)
    return np.array(out)
