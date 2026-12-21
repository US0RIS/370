"""Pre-registered test G5 (FREEZE.md): linear cloud-flagged feature behind the E02 posterior positions in the NOAA-18
AVHRR GHRSST L3U pass 20:43 UTC 7 Mar 2014 (BoM/IMOS, NCI THREDDS qm43).  Also writes a quicklook PNG.
Output: avhrr_g5.json, avhrr_noaa18_2043_quicklook.png"""
import json, sys, numpy as np, netCDF4 as N, datetime as dt, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, 'experiments/E14_imagery_exhaustion')
from avhrr_l3u_coverage import posterior_paths, at, T0
rng = np.random.default_rng(1843)
F = 'data/cache/e14/avhrr_l3u/20140307204315-ABOM-L3U_GHRSST-SSTskin-AVHRR18_D-Des-v02.0-fv02.0.nc'
KM = 111.2
AL = -np.arange(0, 15.01, 0.5)

def bearing(la1, lo1, la2, lo2):
    a, b, c, d = map(np.radians, (la1, lo1, la2, lo2))
    return np.degrees(np.arctan2(np.sin(d - b) * np.cos(c), np.cos(a) * np.sin(c) - np.sin(a) * np.cos(c) * np.cos(d - b))) % 360

def heads_at(paths, t):
    H = []
    for T, la, lo, w in paths:
        if t < T[0] or t > T[-1]: continue
        k = min(max(np.searchsorted(T, t) - 1, 0), len(T) - 2); H.append(bearing(la[k], lo[k], la[k + 1], lo[k + 1]))
    return np.concatenate(H) if H else np.zeros(0)

if __name__ == '__main__':
    d = N.Dataset(F); lat = d['lat'][:].astype(float); lon = d['lon'][:].astype(float)
    ref = dt.datetime.strptime(str(N.num2date(d['time'][0], d['time'].units)), '%Y-%m-%d %H:%M:%S')
    sw = ~np.ma.getmaskarray(d['satellite_zenith_angle'][0]); sst = d['sea_surface_temperature'][0]
    masked = (np.ma.getmaskarray(sst) & sw).astype(float)     # cloud/invalid flagged inside swath
    tsec = (ref - T0).total_seconds() + np.ma.filled(d['sst_dtime'][0].astype(float), np.nan)
    rowt = np.array([np.nanmedian(r[np.isfinite(r)]) if np.isfinite(r).any() else np.nan for r in tsec])
    dla, dlo = lat[1] - lat[0], lon[1] - lon[0]
    paths = posterior_paths(); S = []
    for i in np.where(np.isfinite(rowt))[0][::5]:
        P = at(paths, rowt[i]); H = heads_at(paths, rowt[i])
        if not len(P): continue
        ii = np.round((P[:, 0] - lat[0]) / dla).astype(int); jj = np.round((P[:, 1] - lon[0]) / dlo).astype(int)
        ok = (np.abs(ii - i) <= 2) & (jj >= 0) & (jj < len(lon))
        ok[ok] &= sw[ii[ok], jj[ok]]
        for k in np.where(ok)[0]: S.append((P[k, 0], P[k, 1], rowt[i], P[k, 2], H[k]))
    S = np.array(S)
    def stat(la, lo, hd, img=masked):
        def vals(cross):
            h = np.radians(hd)[:, None]; a = AL[None, :]
            dn = a * np.cos(h) - cross * np.sin(h); de = a * np.sin(h) + cross * np.cos(h)
            pla = la[:, None] + dn / KM; plo = lo[:, None] + de / (KM * np.cos(np.radians(la[:, None])))
            i = np.round((pla - lat[0]) / dla).astype(int); j = np.round((plo - lon[0]) / dlo).astype(int)
            good = (i >= 0) & (i < len(lat)) & (j >= 0) & (j < len(lon))
            v = np.where(good, img[np.clip(i, 0, len(lat) - 1), np.clip(j, 0, len(lon) - 1)], np.nan)
            s = np.where(good, sw[np.clip(i, 0, len(lat) - 1), np.clip(j, 0, len(lon) - 1)], False)
            return np.where(s, v, np.nan)
        seg = vals(0.0); fl = np.concatenate([vals(c) for c in (3, 4, 5, 6, -3, -4, -5, -6)], 1)
        return np.nanmean(seg, 1) - np.nanmean(fl, 1), np.nanmean(fl, 1)
    dd, mfl = stat(S[:, 0], S[:, 1], S[:, 4]); Dobs = float(np.nanmax(dd)); k = int(np.nanargmax(dd))
    null = []; tries = 0
    print('imaged samples', len(S), 'weight', S[:, 3].sum(), 'D_obs', Dobs, flush=True)
    while len(null) < 500 and tries < 20000:
        tries += 1
        dist = rng.uniform(300, 1500); b = np.radians(rng.uniform(0, 360))
        la = S[:, 0] + dist * np.cos(b) / KM; lo = S[:, 1] + dist * np.sin(b) / (KM * np.cos(np.radians(S[:, 0])))
        i = np.round((la - lat[0]) / dla).astype(int); j = np.round((lo - lon[0]) / dlo).astype(int)
        good = (i >= 0) & (i < len(lat)) & (j >= 0) & (j < len(lon))
        good[good] &= sw[i[good], j[good]]
        if good.mean() < 0.3: continue   # relaxed from 0.8 (no 0.8 shift exists: posterior curve spans the received swath)
        if len(null) % 100 == 0: print('shift', len(null), tries, flush=True)
        x, _ = stat(la[good], lo[good], S[good, 4]); null.append(np.nanmax(x))
    null = np.array(null) if null else np.array([np.nan])
    out = dict(file=F.split('/')[-1], n_samples_imaged=int(len(S)), weight_imaged=float(S[:, 3].sum()),
               scan_time_utc_s=[float(S[:, 2].min()), float(S[:, 2].max())],
               lat_range=[float(S[:, 0].min()), float(S[:, 0].max())], lon_range=[float(S[:, 1].min()), float(S[:, 1].max())],
               masked_frac_at_positions=float(np.mean(masked[np.round((S[:, 0] - lat[0]) / dla).astype(int), np.round((S[:, 1] - lon[0]) / dlo).astype(int)])),
               D_obs=Dobs, D_at=[float(x) for x in S[k]], D_at_flank_masked=float(mfl[k]),
               n_shift=int(len(null)), shift_tries=int(tries), p_shift=float((np.sum(null >= Dobs) + 1) / (len(null) + 1)), null_pct=[float(x) for x in np.nanpercentile(null, [50, 95, 99])] if np.isfinite(null).any() else None)
    print(out); json.dump(out, open('experiments/E14_imagery_exhaustion/avhrr_g5.json', 'w'), indent=1)
    bi = (lat > -25) & (lat < 8); bj = (lon > 80) & (lon < 105)
    img = np.ma.filled(sst.astype(float), np.nan)[np.ix_(bi, bj)]
    fig, ax = plt.subplots(figsize=(8, 10))
    ax.imshow(np.where(sw[np.ix_(bi, bj)], img, np.nan), extent=[lon[bj][0], lon[bj][-1], lat[bi][0], lat[bi][-1]], origin='lower', cmap='viridis')
    ax.scatter(S[::5, 1], S[::5, 0], s=0.5, c='r'); ax.set_title('NOAA-18 AVHRR L3U SST (clear sky; blank = cloud/outside) 20:43 UTC\nred: E02 posterior at scan time')
    plt.savefig('experiments/E14_imagery_exhaustion/avhrr_noaa18_2043_quicklook.png', dpi=70)
