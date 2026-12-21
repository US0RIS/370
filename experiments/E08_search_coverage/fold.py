"""Fold 2014-17 sonar coverage (E08 mask) into the E02 end-point posterior, with descent-radius and POD sensitivity."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
rng = np.random.default_rng(7)
cv = np.load('experiments/E08_search_coverage/coverage_mask_0p005.npz'); M, la, lo = cv['mask'], cv['lat'], cv['lon']; G = 0.005
MODES = ['LNAV', 'CTT', 'CMT', 'CTH', 'CMH']
def ends(tag):
    Z = {m: json.load(open(f'experiments/E02_path_ensemble/out/{m}{tag}.json'))['log_evidence'] for m in MODES}
    z0 = max(Z.values()); w = {m: np.exp(Z[m] - z0) for m in MODES}; s = sum(w.values())
    E = []
    for m in MODES:
        n = int(round(w[m] / s * 20000))
        if n == 0: continue
        d = np.load(f'experiments/E02_path_ensemble/out/{m}{tag}_samples.npz'); k = rng.choice(len(d['X']), n)
        E.append(np.c_[d['lat'][-1][k], d['lon'][-1][k]])   # 00:19:37
    return np.vstack(E)
def covered(lat, lon):
    iy = np.floor((lat - la[0] + G/2) / G).astype(int); ix = np.floor((lon - lo[0] + G/2) / G).astype(int)
    ok = (iy >= 0) & (iy < la.size) & (ix >= 0) & (ix < lo.size)
    c = np.zeros(lat.shape, bool); c[ok] = M[iy[ok], ix[ok]] > 0; return c
out = {}
for tag in ['', '_no2314']:
    E = ends(tag)
    for R_nm in [10, 20, 40]:   # descent end within a disc of radius R (uniform area); 10-20 nm ~ uncontrolled, 40 nm ~ glide
        r = R_nm * 1.852 * np.sqrt(rng.random(len(E))); th = 2 * np.pi * rng.random(len(E))
        lat = E[:, 0] + r * np.cos(th) / 111.195; lon = E[:, 1] + r * np.sin(th) / (111.195 * np.cos(np.radians(E[:, 0])))
        c = covered(lat, lon); fc = c.mean()
        for pod in [0.7, 0.9, 0.95]:
            post_unsearched = (1 - fc) / (1 - pod * fc)   # P(not in covered | not found)
            out[f'{tag or "with2314"}_R{R_nm}_POD{pod}'] = dict(frac_in_covered=round(float(fc), 3), P_outside_after_null=round(float(post_unsearched), 3),
                                                              P_inside_missed=round(float(1 - post_unsearched), 3))
        if tag == '' and R_nm == 20:
            wts = np.where(c, 0.1, 1.0)   # POD 0.9
            fig, ax = plt.subplots(1, 2, figsize=(15, 7))
            ax[0].pcolormesh(lo, la, np.ma.masked_equal(M, 0), cmap='Greys', vmin=0, vmax=1.5, shading='auto')
            ax[0].scatter(lon[::4], lat[::4], s=1, c=np.where(c[::4], 'b', 'r'), alpha=0.4)
            ax[0].set_title('E08: 2014-17 sonar coverage (grey) vs E02 end points + 20 NM descent\nblue = inside coverage, red = outside'); ax[0].set_xlim(84, 98); ax[0].set_ylim(-41.5, -28)
            bins = np.arange(-42, -27, 0.5)
            ax[1].hist(lat, bins, alpha=0.5, label='prior (E02, no fuel model)', density=True)
            ax[1].hist(lat, bins, weights=wts, alpha=0.5, label='after 2014-17 null, POD 0.9', density=True)
            ax[1].set_xlabel('impact latitude'); ax[1].legend(); ax[1].set_title('latitude posterior before/after negative search')
            plt.savefig('figures/E08_coverage_fold.png', dpi=100, bbox_inches='tight')
            q = lambda w: np.round(np.percentile(np.repeat(lat, (w * 10).astype(int)), [2.5, 16, 50, 84, 97.5]), 2).tolist()
            out['latitude_quantiles_prior'] = q(np.ones_like(lat)); out['latitude_quantiles_after_null_POD0.9'] = q(wts)
print(json.dumps(out, indent=1)); json.dump(out, open('experiments/E08_search_coverage/results.json', 'w'), indent=1)
