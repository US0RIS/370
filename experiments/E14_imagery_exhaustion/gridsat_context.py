"""GridSat-B1 (NOAA CDR, ISCCP B1 geostationary IR 11 um, 0.07 deg, 3-hourly) at 18, 21 UTC 7 Mar and 00 UTC 8 Mar
2014: which geostationary satellite supplied the pixels, and the IR brightness temperature at the E02 posterior
positions at those times (cloud context; G4 of FREEZE.md, descriptive only).  Also a 7th-arc strip at 00 UTC
(the nearest frame to fuel exhaustion ~00:17).  Output: gridsat_context.json, gridsat_*.png"""
import json, numpy as np, netCDF4 as N, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = 'data/cache/e14/gridsat/'
W = json.load(open('experiments/E02_path_ensemble/out/combined_summary.json'))['with2314']['mode_weights']

def frame(tag):
    # NB: the file's valid_range is in physical units but netCDF4 applies it to packed ints -> unpack manually
    d = N.Dataset(D + f'GRIDSAT-B1.{tag}.v02r01.nc'); v = d['irwin_cdr']; v.set_auto_maskandscale(False)
    lat, lon = d['lat'][:], d['lon'][:]
    raw = v[0]; ir = np.where(raw == v._FillValue, np.nan, raw * 0.01 + 200.0)
    s = d['satid_ir']; s.set_auto_maskandscale(False); sid = s[0]
    nm = d['satname']; nm.set_auto_maskandscale(False)
    names = [b''.join(bytes(c) for c in x).split(b'\x00')[0].decode() for x in nm[0]]
    return lat, lon, ir, sid, names, d['satlon'][0][:]

def posterior_at(t_s):
    P = []
    for m in ('LNAV', 'CTT', 'CTH'):
        z = np.load(f'experiments/E02_path_ensemble/out/{m}_samples.npz'); T = z['times']
        if t_s < T[0] or t_s > T[-1]: continue
        k = min(max(np.searchsorted(T, t_s) - 1, 0), len(T) - 2); f = (t_s - T[k]) / (T[k + 1] - T[k])
        la = z['lat'][k] + f * (z['lat'][k + 1] - z['lat'][k]); lo = z['lon'][k] + f * (z['lon'][k + 1] - z['lon'][k])
        P.append(np.c_[la, lo, np.full(len(la), W[m] / len(la))])
    return np.vstack(P) if P else None

if __name__ == '__main__':
    out = {}
    for tag, ts in (('2014.03.07.18', 18 * 3600), ('2014.03.07.21', 21 * 3600), ('2014.03.08.00', 24 * 3600)):
        lat, lon, ir, sid, names, slon = frame(tag)
        bi = (lat > -45) & (lat < 15); bj = (lon > 75) & (lon < 110)
        sub = ir[np.ix_(bi, bj)]; s = sid[np.ix_(bi, bj)]
        u, c = np.unique(np.asarray(s.filled(-1) if hasattr(s, 'filled') else s), return_counts=True)
        r = dict(satellites=names, satlon=[float(x) for x in slon], satid_counts_box=dict(zip([int(x) for x in u], [int(x) for x in c])),
                 ir_valid_frac_box=float(np.isfinite(sub).mean()))
        P = posterior_at(ts)
        if P is not None:
            i = np.clip(np.searchsorted(lat, P[:, 0]), 0, len(lat) - 1); j = np.clip(np.searchsorted(lon, P[:, 1]), 0, len(lon) - 1)
            v = ir[i, j]; w = P[:, 2] / P[:, 2].sum(); ok = np.isfinite(v)
            r['posterior_ir_K_pct'] = [float(x) for x in np.nanpercentile(v, [5, 50, 95])]
            r['posterior_frac_colder_260K'] = float(np.sum(w[ok] * (v[ok] < 260)) / w[ok].sum())
            r['posterior_frac_valid'] = float(w[ok].sum())
        out[tag] = r; print(tag, r)
        fig, ax = plt.subplots(figsize=(7, 10))
        ax.imshow(sub, extent=[lon[bj][0], lon[bj][-1], lat[bi][0], lat[bi][-1]], origin='lower', cmap='gray_r', vmin=200, vmax=300)
        if P is not None: ax.scatter(P[::10, 1], P[::10, 0], s=0.3, c='r')
        ax.set_title(f'GridSat-B1 IR 11um {tag} UTC (E02 posterior positions red)'); plt.tight_layout()
        plt.savefig(f'experiments/E14_imagery_exhaustion/gridsat_{tag}.png', dpi=70); plt.close()
    json.dump(out, open('experiments/E14_imagery_exhaustion/gridsat_context.json', 'w'), indent=1)
