"""AVHRR night passes in the BoM/IMOS GHRSST L3U archive (NCI THREDDS qm43, HRPT reception, 0.02 deg, per-pass files with
per-pixel sst_dtime and satellite_zenith_angle), 7 March 2014 17:00-21:00 UTC (NOAA-18, NOAA-19 descending).
For each pass: swath footprint (pixels with a valid satellite zenith angle), the time at which it scanned each
E02 posterior aircraft position (posterior positions >= 19:41) and the northern-segment box 2-9N 88-97E, whether
the aircraft position at that moment was inside the swath, and the clear-sky (valid SST) fraction there (pixels examined).
Output: avhrr_l3u_coverage.json"""
import glob, json, numpy as np, netCDF4 as N, datetime as dt
W = json.load(open('experiments/E02_path_ensemble/out/combined_summary.json'))['with2314']['mode_weights']
T0 = dt.datetime(2014, 3, 7)

def posterior_paths():
    out = []
    for m in ('LNAV', 'CTT', 'CTH'):
        z = np.load(f'experiments/E02_path_ensemble/out/{m}_samples.npz'); out.append((z['times'], z['lat'], z['lon'], W[m] / z['lat'].shape[1]))
    return out

def at(paths, t):
    P = []
    for T, la, lo, w in paths:
        if t < T[0] or t > T[-1]: continue
        k = min(max(np.searchsorted(T, t) - 1, 0), len(T) - 2); f = (t - T[k]) / (T[k + 1] - T[k])
        P.append(np.c_[la[k] + f * (la[k + 1] - la[k]), lo[k] + f * (lo[k + 1] - lo[k]), np.full(la.shape[1], w)])
    return np.vstack(P) if P else np.zeros((0, 3))

if __name__ == '__main__':
    paths = posterior_paths(); res = {}
    for f in sorted(glob.glob('data/cache/e14/avhrr_l3u/*.nc')):
        d = N.Dataset(f); lat = d['lat'][:]; lon = d['lon'][:]
        ref = dt.datetime.strptime(str(N.num2date(d['time'][0], d['time'].units)), '%Y-%m-%d %H:%M:%S')
        sza = d['satellite_zenith_angle'][0]; sw = ~np.ma.getmaskarray(sza)
        dtm = d['sst_dtime'][0]; sst = d['sea_surface_temperature'][0]
        clear = ~np.ma.getmaskarray(sst)
        tsec = (ref - T0).total_seconds() + np.ma.filled(dtm.astype(float), np.nan)
        r = dict(platform=d.platform, start=d.time_coverage_start, end=d.time_coverage_end,
                 swath_lon_range=[float(lon[sw.any(0)].min()), float(lon[sw.any(0)].max())],
                 swath_lat_range=[float(lat[sw.any(1)].min()), float(lat[sw.any(1)].max())])
        # time of scan as a function of latitude (median over valid pixels per row) -> used where SST masked
        rowt = np.array([np.nanmedian(tsec[i][np.isfinite(tsec[i])]) if np.isfinite(tsec[i]).any() else np.nan for i in range(len(lat))])
        # posterior: aircraft position at the scan time of its own location (iterate twice)
        hits = []
        for i in np.where(np.isfinite(rowt))[0][::10]:
            t = rowt[i]; P = at(paths, t)
            if not len(P): continue
            ii = np.clip(np.round((P[:, 0] - lat[0]) / (lat[1] - lat[0])).astype(int), 0, len(lat) - 1)
            jj = np.clip(np.round((P[:, 1] - lon[0]) / (lon[1] - lon[0])).astype(int), 0, len(lon) - 1)
            near = np.abs(ii - i) <= 5   # aircraft at the latitude being scanned now (+-0.1 deg)
            inside = near & sw[ii, jj]
            if inside.any(): hits.append((t, P[inside, 2].sum(), clear[ii[inside], jj[inside]].mean()))
        if hits:
            h = np.array(hits); r['posterior_hits'] = dict(t_range=[float(h[:, 0].min()), float(h[:, 0].max())],
                                                         summed_weight_rowwise=float(h[:, 1].sum()), clear_frac_mean=float(h[:, 2].mean()))
        # northern segment box 2-9N 88-97E: scan time and coverage
        bi = (lat >= 2) & (lat <= 9); bj = (lon >= 88) & (lon <= 97)
        sub = sw[np.ix_(bi, bj)]
        r['north_box_frac_in_swath'] = float(sub.mean())
        if sub.any():
            tt = tsec[np.ix_(bi, bj)]; r['north_box_scan_time_s'] = [float(np.nanmin(tt)), float(np.nanmax(tt))] if np.isfinite(tt).any() else None
            r['north_box_clear_frac_of_swath'] = float(clear[np.ix_(bi, bj)][sub].mean())
        res[f.split('/')[-1]] = r; print(f.split('/')[-1][:60], r)
    json.dump(res, open('experiments/E14_imagery_exhaustion/avhrr_l3u_coverage.json', 'w'), indent=1)
