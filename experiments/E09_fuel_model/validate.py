"""E09 controls for the table-based fuel model.
 C1 leave-one-table-out (LRC / M0.84 / holding) and out-of-sample Ulich MRC & CI52 reconstructions.
 C2 Boeing Appendix 1.6E Table 4 (positive control): endurance from arc 1 (18:28) with 73,908 lb fuel, ISA,
    constant FL/TAS, for 22 FL/speed combinations.  Source: SIR Appendix 1.6E text (secondary transcription,
    gmkf7vfyfb-web/flight-mh370-revisited 'boeing_performance_appendix_1_6E.txt'; data/raw/docs/).
 C3 Boeing Appendix 1.6E Table 3 segment burns 17:07-18:28.
 C4 MH370 ACARS 17:01:43-17:06:43 level cruise (SIR/Factual Table 1.9A), burn from GWT (40 lb resolution).
 C5 MH371 (9M-MRO, previous flight) 5-min ACARS, constant-altitude cruise intervals, burn from GWT.
    Provenance UNVERIFIED (spreadsheet in a third-party repo); reported separately.
"""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, 'experiments/E09_fuel_model')
from fuelmodel import FuelModel, isa, T0
LB = 0.45359237
out = {}

# ---------- C1
res = {}
for hold_out in ['lrc', 'm084', 'hold']:
    keep = tuple(t for t in ('lrc', 'm084', 'hold') if t != hold_out)
    fm = FuelModel(tables=keep)
    from fuelmodel import load_points
    W, FL, M, FF, src = load_points((hold_out,)); k = FL >= 200
    if hold_out == 'hold': k &= M >= 0.6     # only the part of the holding grid inside the cruise-Mach domain
    pred = fm.ff_engine_isa(W[k], FL[k], M[k]); r = np.log(FF[k] / pred)
    res[hold_out] = dict(n=int(k.sum()), mean=float(r.mean()), rms=float(np.sqrt((r ** 2).mean())), p95abs=float(np.percentile(abs(r), 95)))
fm = FuelModel()
for t in ['mrc', 'ci52']:
    W, FL, M, FF, src = load_points((t,)); k = FL >= 250
    r = np.log(FF[k] / fm.ff_engine_isa(W[k], FL[k], M[k]))
    res[t + '_ulich_reconstruction'] = dict(n=int(k.sum()), mean=float(r.mean()), rms=float(np.sqrt((r ** 2).mean())))
res['in_sample_rms'] = float(fm.resid.std())
out['C1_tables'] = res

# ---------- C2 Boeing Table 4
fuel0 = 73908 * LB; zfw = (480600 - 96562.5) * LB
T4 = [(400, 494, .861, 5.0, 2491), (400, 475, .828, 5.9, 2803), (400, 469, .818, 6.0, 2806), (400, 417, .727, 6.1, 2538),
      (350, 500, .867, 4.7, 2356), (350, 475, .824, 5.6, 2657), (350, 466, .824, 5.9, 2747), (350, 443, .769, 6.2, 2711),
      (350, 400, .694, 6.6, 2624), (300, 500, .848, 4.5, 2270), (300, 437, .742, 5.7, 2523), (300, 416, .706, 6.1, 2552),
      (300, 323, .548, 6.8, 2181), (250, 471, .782, 4.6, 2151), (250, 383, .642, 6.1, 2363), (250, 291, .483, 6.8, 1970)]
def endurance(fm, fl, m, pda, kT=0.03, disa=0.0, f0=fuel0, w0=zfw, dt=60.0):
    f = f0; t = 0.0
    while f > 0:
        ff = fm.ff_total(w0 + f, fl, m, disa, kT, pda)
        h = min(dt, f / ff * 3600); f -= ff * h / 3600; t += h
    return t / 3600
rows = []
for fl, tas, mach_pr, hrs, nm in T4:
    _, T = isa(fl); m_tas = tas / (661.4786 * np.sqrt(T / T0))
    inside = fm.mrange[0] - 0.01 <= m_tas <= fm.mrange[1] + 0.01
    e0 = endurance(fm, fl, m_tas, 0.0); e15 = endurance(fm, fl, m_tas, 0.015)
    rows.append(dict(FL=fl, TAS=tas, mach_printed=mach_pr, mach_from_TAS=round(float(m_tas), 3), boeing_h=hrs,
                     model_h_pda0=round(e0, 2), model_h_pda1p5=round(e15, 2), nm_check=round(tas * hrs), boeing_nm=nm,
                     in_table_domain=bool(inside)))
df = pd.DataFrame(rows); print(df.to_string())
dom = df[df.in_table_domain]
for c in ['model_h_pda0', 'model_h_pda1p5']:
    d = dom[c] - dom.boeing_h
    out.setdefault('C2_boeing_table4', {})[c] = dict(n=int(len(dom)), mean_diff_h=round(float(d.mean()), 3), rms_h=round(float(np.sqrt((d ** 2).mean())), 3),
                                                     max_abs_h=round(float(abs(d).max()), 3), mean_frac=round(float((d / dom.boeing_h).mean()), 4))
out['C2_boeing_table4']['rows'] = rows

# ---------- C3 Boeing Table 3 (ISA, segment-by-segment from 96,563 lb)
T3 = [(0.36, 350, 0.829, 91242), (0.023, 350, 0.815, 90911), (0.54, 300, 0.865, 81104), (0.34, 300, 0.852, 75425), (0.092, 300, 0.838, 73908)]
for pda in (0.0, 0.015):
    f = 96562.5 * LB; seg = []
    for hrs, fl, m, end_lb in T3:
        n = 20
        for _ in range(n): f -= fm.ff_total(zfw + f, fl, m, 0, 0.03, pda) * hrs / n
        seg.append((round(f / LB), end_lb))
    out.setdefault('C3_boeing_table3', {})[f'pda{pda}'] = dict(segments_model_vs_boeing_lb=seg, arc1_model_kg=round(f), arc1_boeing_kg=round(73908 * LB))

# ---------- C4 MH370 ACARS level cruise 17:01:43-17:06:43 (GWT 481,880 -> 480,600 lb; FQIS 44,500 -> 43,800 kg)
burn_obs = (481880 - 480600) * LB; w = 0.5 * (481880 + 480600) * LB
disa = -43.85 - (isa(350)[1] - 273.15)
pred = {p: float(fm.ff_total(w, 350, 0.820, disa, 0.03, p) / 12) for p in (0.0, 0.015)}
out['C4_mh370_acars'] = dict(obs_burn_kg_from_GWT=round(burn_obs, 1), gwt_resolution_kg=round(40 * LB, 1), obs_burn_kg_from_FQIS='700 +/- 100 (rounding)',
                             disa_C=round(float(disa), 1), pred_pda0=round(pred[0.0], 1), pred_pda1p5=round(pred[0.015], 1),
                             ratio_obs_pred_pda0=round(burn_obs / pred[0.0], 3),
                             note='level-off at 17:01:43 (34,998 ft); M 0.819->0.821, so a small acceleration term may be included')

# ---------- C5 MH371 (unverified provenance)
try:
    ac = pd.read_excel('data/raw/acars/mh371-acars.xlsx')
    t = np.array([x.hour * 3600 + x.minute * 60 + x.second for x in ac.UT]); r = []
    for i in range(len(ac) - 1):
        a, b = ac.iloc[i], ac.iloc[i + 1]
        if abs(a.ALT - b.ALT) < 30 and a.ALT > 25000 and abs(a.MACH - b.MACH) < 0.006:
            fl = 0.5 * (a.ALT + b.ALT) / 100; m = 0.5 * (a.MACH + b.MACH); W = 0.5 * (a.GWT + b.GWT) * LB
            sat = 0.5 * (a.SAT + b.SAT); dI = sat - (isa(fl)[1] - 273.15); dt = (t[i + 1] - t[i]) / 3600
            obs = (a.GWT - b.GWT) * LB
            r.append(dict(fl=fl, mach=m, W=W, disa=dI, obs=obs, pred0=float(fm.ff_total(W, fl, m, dI, 0.03, 0.0) * dt)))
    r = pd.DataFrame(r); ratio = r.obs.sum() / r.pred0.sum()
    by = r.groupby((r.fl / 10).round() * 10).apply(lambda g: pd.Series(dict(n=len(g), ratio=g.obs.sum() / g.pred0.sum(), disa=g.disa.mean(), mach=g.mach.mean())))
    print(by)
    # interval-to-interval scatter -> ratio uncertainty by blocks of 6 intervals (30 min)
    blk = np.array([r.obs[i:i + 6].sum() / r.pred0[i:i + 6].sum() for i in range(0, len(r) - 5, 6)])
    out['C5_mh371_unverified'] = dict(n_intervals=int(len(r)), total_obs_kg=round(float(r.obs.sum())), total_pred_pda0_kg=round(float(r.pred0.sum())),
                                      ratio_obs_over_pred_pda0=round(float(ratio), 4), block30min_ratio_sd=round(float(blk.std(ddof=1)), 4),
                                      by_FL=json.loads(by.round(4).to_json(orient='index')))
except FileNotFoundError:
    out['C5_mh371_unverified'] = 'file missing'
print(json.dumps({k: v for k, v in out.items() if k != 'C2_boeing_table4'}, indent=1))
print(json.dumps({k: v for k, v in out['C2_boeing_table4'].items() if k != 'rows'}, indent=1))
json.dump(out, open('experiments/E09_fuel_model/validation.json', 'w'), indent=1)
