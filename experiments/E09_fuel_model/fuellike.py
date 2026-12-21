"""E09: fuel-exhaustion likelihood (importable). See README.md for every prior and its source.

fuel_like(LAT, LON, TIMES, mach, fl, wind, prior=PRIOR_MAIN, K=24, seed=0) -> dict of per-sample likelihoods (1/s)
LAT, LON: (len(TIMES), n) positions of each sample at TIMES (first entry = 19:41:02.9), mach/fl: (n,)."""
import json, numpy as np
from scipy.interpolate import RegularGridInterpolator
from fuelmodel import FuelModel, isa, T0
from flight import fl_to_pressure
LB = 0.45359237; R = 6371.0088
hms = lambda h, m, s, d=0: d * 86400 + h * 3600 + m * 60 + s
T1828, T1941, T0019 = hms(18, 28, 6), hms(19, 41, 2.906), hms(0, 19, 29.4, 1)
F0707 = 96562.5 * LB
SEG = [(0.36, 350, 0.829), (0.023, 350, 0.815), (0.54, 300, 0.865), (0.34, 300, 0.852), (0.092, 300, 0.838)]  # Boeing App.1.6E Table 3
DISA1 = {350: 10.4, 300: 13.3}                                                                            # ERA5 / ACARS SAT
PRIOR_MAIN = dict(b=(1.01, 0.02), kT=(0.03, 0.01), edge_sd=0.03, p_packs_off=0.15, dpack=(55, 90),
                  a1_lo=0.87, a1_hi=1.02, a1_sd=0.03, dd1_sd=1.5, zfw=(174300, 100), lat28=(6.0, 6.8),
                  p_cruise=0.5, eps_mean=0.15, man=(0, 600), boot=(120, 222), tau=(0, 900), c_tau=0.22,
                  kernel_s=180.0, env_cut=-0.03)
_fm = None; _hold = None

def model():
    global _fm, _hold
    if _fm is None:
        _fm = FuelModel()
        g = json.load(open('data/cache/fuel/tables.json'))['tables']['hold_mach']
        v = np.array([[x if x is not None else np.nan for x in r] for r in g['v']])
        _hold = RegularGridInterpolator((np.array(g['w']) * 1000, np.array(g['fl'])), v, bounds_error=False, fill_value=None)
    return _fm

def gcdist(la1, lo1, la2, lo2):
    p1, p2 = np.radians(la1), np.radians(la2); dl = np.radians(lo2 - lo1)
    return 2 * R * np.arcsin(np.sqrt(np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2))

def fuel_like(LAT, LON, TIMES, mach, fl, wind, prior=PRIOR_MAIN, K=24, seed=0, return_draws=False):
    P = dict(PRIOR_MAIN); P.update(prior)
    fm = model(); rng = np.random.default_rng(seed)
    n = len(mach); sh = (n, K)
    p = fl_to_pressure(fl); dI = np.empty((len(TIMES), n))
    for i, t in enumerate(TIMES):
        _, _, T = wind(t, p, LAT[i], LON[i]); dI[i] = T - isa(fl)[1]
    b = rng.normal(*P['b'], sh); kT = rng.normal(*P['kT'], sh)
    edge = (mach < 0.74) | (mach > 0.84)
    b = b * (1 + np.where(edge[:, None], rng.normal(0, P['edge_sd'], sh), 0.0))
    dpack = np.where(rng.random(sh) < P['p_packs_off'], rng.uniform(*P['dpack'], sh), 0.0)
    a1 = rng.uniform(P['a1_lo'], P['a1_hi'], sh) * rng.normal(1.0, P['a1_sd'], sh)
    dd1 = rng.normal(0, P['dd1_sd'], sh); zfw = rng.normal(*P['zfw'], sh)
    F = np.full(sh, F0707)
    for hrs, sfl, m in SEG:                                  # 17:07 -> 18:28
        for _ in range(3):
            F = F - fm.ff_total(zfw + F, sfl, m, DISA1[sfl] + dd1, kT, 0.0, dpack) * b * a1 * hrs / 3
    F1828 = F.copy()
    la28 = rng.uniform(*P['lat28'], sh)                      # 18:28 -> 19:41
    dist = gcdist(la28, 95.95, LAT[0][:, None], LON[0][:, None])
    dt1 = (T1941 - T1828) / 3600
    cruise = rng.random(sh) < P['p_cruise']
    eps = rng.exponential(P['eps_mean'], sh) if P['eps_mean'] > 0 else np.zeros(sh)
    _, Tfl = isa(fl); a_snd = 661.4786 * np.sqrt((Tfl[:, None] + dI[0][:, None]) / T0)
    m_gc = dist / 1.852 / dt1 / a_snd; m_req = m_gc * (1 + eps)
    m_hold = _hold(np.stack([np.clip((zfw + F).ravel(), 140e3, 300e3), np.clip(np.repeat(fl, K), 15, 430)], -1)).reshape(sh)
    m_pre = np.where(cruise, mach[:, None], np.maximum(m_req, m_hold))
    feasible = np.where(cruise, m_gc <= mach[:, None] + 0.03, m_req <= 0.87)
    for _ in range(4):
        F = F - fm.ff_total(zfw + F, fl[:, None], np.clip(m_pre, 0.45, 0.87), dI[0][:, None], kT, 0.0, dpack) * b * dt1 / 4
    F = F - rng.uniform(*P['man'], sh)
    F1941 = F.copy()
    env = fm.envelope_margin(zfw + F, fl[:, None], mach[:, None])
    tgrid = np.arange(T1941, T0019 + 3 * 3600, 120.0)
    texh = np.full(sh, np.nan)
    for t in tgrid[1:]:                                      # 19:41 -> exhaustion
        w_ = int(np.clip(np.searchsorted(TIMES, t - 60) - 1, 0, len(TIMES) - 2))
        fr = np.clip((t - 60 - TIMES[w_]) / (TIMES[w_ + 1] - TIMES[w_]), 0, 1)
        dIt = dI[w_] * (1 - fr) + dI[w_ + 1] * fr
        Fn = F - fm.ff_total(zfw + np.maximum(F, 0), fl[:, None], mach[:, None], dIt[:, None], kT, 0.0, dpack) * b * 120 / 3600
        cross = (F > 0) & (Fn <= 0)
        texh = np.where(cross & np.isnan(texh), t - 120 + 120 * F / np.maximum(F - Fn, 1e-9), texh)
        F = Fn
        if not np.isnan(texh).any(): break
    texh = np.where(np.isnan(texh), tgrid[-1] + 3600, texh)
    tt = T0019 - rng.uniform(*P['boot'], sh) - P['c_tau'] * rng.uniform(*P['tau'], sh)
    s = P['kernel_s']
    lk = np.exp(-0.5 * ((texh - tt) / s) ** 2) / (s * np.sqrt(2 * np.pi))
    ok = env > P['env_cut']
    out = dict(L=np.mean(lk * feasible * ok, 1), L_noenv=np.mean(lk * feasible, 1),
               L_cruise=np.sum(lk * feasible * ok * cruise, 1) / np.maximum(cruise.sum(1), 1),
               L_slow=np.sum(lk * feasible * ok * ~cruise, 1) / np.maximum((~cruise).sum(1), 1),
               texh_med=np.median(texh, 1), F1828_med=np.median(F1828, 1), F1941_med=np.median(F1941, 1),
               frac_env_bad=np.mean(~ok, 1), frac_infeasible=np.mean(~feasible, 1))
    if return_draws: out.update(texh=texh, F1828=F1828, F1941=F1941, tt=tt)
    return out
