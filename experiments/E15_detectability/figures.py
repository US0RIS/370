"""E15 summary figure (static PNG): (a) D1 detection rate vs view zenith by satellite with false-positive rate,
(b) parallax test, (c) peak excess radiance of aircraft vs controls with the E12 candidate marked,
(d) radiant intensity of detected airliners vs the candidate."""
import json, glob, sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from mh370detect.stats import wilson
D = REPO / 'experiments/E15_detectability'
C1, C2, C3, INK, INK2 = '#257de0', '#f47230', '#00b894', '#191919', '#666666'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.spines.top': False, 'axes.spines.right': False})
rows = [json.loads(l) for f in glob.glob(str(D / 'out/npp_*.jsonl')) + glob.glob(str(D / 'out/j01_*.jsonl')) for l in open(f)]
AC = [r for r in rows if r['kind'] == 'aircraft' and r['lza'] >= 90]
CT = [r for r in rows if r['kind'] in ('N1', 'N2') and r.get('lza', 0) >= 90 and 'd1' in r]
cand = json.loads((D / 'candidate_intensity.json').read_text())
fig, ax = plt.subplots(2, 2, figsize=(12, 9.5))
# (a)
bins = [0, 20, 40, 55, 70]; mids = [10, 30, 47.5, 62.5]
for sat, col, lab, off in (('npp', C1, 'SNPP', -1.2), ('j01', C2, 'NOAA-20', 1.2)):
    ps, lo, hi = [], [], []
    for a, b in zip(bins[:-1], bins[1:]):
        s = [r['d1']['det'] for r in AC if r['sat'] == sat and a <= r['vza'] < b]
        p, l, h = wilson(sum(s), len(s)); ps.append(p); lo.append(p - l); hi.append(h - p)
    ax[0, 0].errorbar(np.array(mids) + off, ps, yerr=[lo, hi], fmt='o-', color=col, lw=2, ms=8, capsize=3, label=lab)
fp = [wilson(sum(r['d1']['det'] for r in CT if a <= r['vza'] < b), sum(1 for r in CT if a <= r['vza'] < b))[0] for a, b in zip(bins[:-1], bins[1:])]
ax[0, 0].plot(mids, fp, 's--', color=INK2, ms=8, label='controls (false positives)')
ax[0, 0].axvline(37.4, color=C3, lw=2); ax[0, 0].text(38, 0.3, 'E12 candidate\nVZA 37.4°', color=INK, fontsize=9)
ax[0, 0].set_xlabel('view zenith angle (°)'); ax[0, 0].set_ylabel('P(D1 detection), moon down'); ax[0, 0].legend(frameon=False)
ax[0, 0].set_title('(a) Airliner lights in VIIRS DNB: detection rate (95% Wilson CI)', loc='left', fontsize=10)
# (b)
P = np.load(D / 'out/parallax_points.npy')
ax[0, 1].plot(P[:, 0], P[:, 1], 'o', color=C1, ms=8, mec='white', mew=1, label='detected aircraft')
x = np.array([0, P[:, 0].max() * 1.05])
ax[0, 1].plot(x, x, '-', color=INK, lw=2, label='model: h·tan(VZA) away from satellite')
ax[0, 1].plot(x, -x, ':', color=INK2, lw=2, label='alternative: toward satellite')
ax[0, 1].set_xlabel('predicted shift (km)'); ax[0, 1].set_ylabel('measured shift of light from ADS-B position,\nalong away-from-satellite direction (km)')
ax[0, 1].legend(frameon=False, loc='lower left'); ax[0, 1].set_title('(b) Parallax test', loc='left', fontsize=10)
# (c)
ea = np.array([r['d1']['z_max'] * r['d1']['s'] * 1e9 for r in AC]); ec = np.array([r['d1']['z_max'] * r['d1']['s'] * 1e9 for r in CT])
T = np.linspace(0, 2, 81)
ax[1, 0].plot(T, [(ea >= t).mean() for t in T], color=C1, lw=2, label=f'aircraft (n={len(ea)})')
ax[1, 0].plot(T, [(ec >= t).mean() for t in T], color=INK2, lw=2, ls='--', label=f'controls (n={len(ec)})')
ax[1, 0].axvline(0.707, color=C3, lw=2); ax[1, 0].text(0.73, 0.5, 'E12 candidate\npeak excess 0.71', fontsize=9)
ax[1, 0].set_yscale('log'); ax[1, 0].set_ylim(1e-3, 1)
ax[1, 0].set_xlabel('peak excess radiance at predicted pixel (nW cm⁻² sr⁻¹)'); ax[1, 0].set_ylabel('fraction ≥ threshold')
ax[1, 0].legend(frameon=False); ax[1, 0].set_title('(c) Brightness exceedance, moon down (2024 noise)', loc='left', fontsize=10)
# (d)
I = np.array([r['d1']['I_W_sr'] for r in AC if r['d1']['det'] and 'I_W_sr' in r['d1']])
ax[1, 1].hist(I, bins=np.arange(0, max(16, I.max() + 1), 1), color=C1, edgecolor='white', linewidth=2)
ax[1, 1].axvspan(cand['I_W_sr_component'], cand['I_W_sr_peak_x_pixel'], color=C3, alpha=0.8)
ax[1, 1].text(cand['I_W_sr_peak_x_pixel'] + 0.3, ax[1, 1].get_ylim()[1] * 0.85, 'E12 candidate\n3.6–3.9 W/sr', fontsize=9)
ax[1, 1].set_xlabel('radiant intensity in DNB band (W sr⁻¹)'); ax[1, 1].set_ylabel('detected aircraft')
ax[1, 1].set_title(f'(d) Detected airliners (n={len(I)}) vs the candidate light', loc='left', fontsize=10)
plt.tight_layout()
(D / 'figures').mkdir(exist_ok=True)
plt.savefig(D / 'figures/E15_summary.png', dpi=90)
print('ok', len(AC), len(CT))
