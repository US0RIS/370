"""Pre-registered tests G1 (TIR young contrail), G2 (VIS point source), G3 (cloud context) of FREEZE.md on the F15 OLS
orbit F15201403072006 (scan of the E02 posterior at 20:29-20:36 UTC), with the four control nights.
TIR DN -> K: EOG/NGDC OLS TIR 8-bit scale, assumed linear 190-310 K (0.47 K/DN); used only to express injection
amplitudes and the 260 K cloud threshold; all statistics are in DN.  Output: f15_g1g2.json"""
import json, numpy as np, scipy.ndimage as ndi
from rasterio.features import rasterize
from shapely.geometry import shape, box
C = 'data/cache/e14/'; T = 'F15201403072006'
W = json.load(open('experiments/E14_imagery_exhaustion/f15_window.json'))
tr = W['meta'][T]['transform']; DX, X0, DY, Y0 = tr[0], tr[2], tr[4], tr[5]
K_PER_DN = 120 / 255.
rng = np.random.default_rng(20141307)

def load(o, lay): return np.load(C + f'f15_{o}_{lay}.npy')

def landmask(shape_):
    bb = box(82, -22, 102, 10); gs = []
    for f in ('data/cache/ne/ne_10m_land.geojson', 'data/cache/ne/ne_10m_minor_islands.geojson'):
        for ft in json.load(open(f))['features']:
            g = shape(ft['geometry'])
            if g.intersects(bb): gs.append(g.intersection(bb))
    from rasterio.transform import Affine
    m = rasterize([(g, 1) for g in gs], out_shape=shape_, transform=Affine(DX, 0, X0, 0, DY, Y0), fill=0, dtype='uint8')
    return ndi.binary_dilation(m > 0, iterations=10)   # ~10 km coastal buffer

def ij(lat, lon):
    return np.floor((lat - Y0) / DY).astype(int), np.floor((lon - X0) / DX).astype(int)

KM_LAT = 111.2
def offsets(lat, hd, along_km, cross_km):
    """points at along (backwards = negative) and cross offsets from (lat, lon) for heading hd (deg)"""
    h = np.radians(hd)
    dn = along_km * np.cos(h) - cross_km * np.sin(h)   # north component
    de = along_km * np.sin(h) + cross_km * np.cos(h)   # east component
    return dn / KM_LAT, de / (KM_LAT * np.cos(np.radians(lat)))

AL = -np.arange(0, 15.01, 0.5)                    # 0..15 km behind the aircraft
def filt(img, lat, lon, hd):
    """f = mean on segment - mean of flanking bands (3-6 km both sides). Vectorised over N segments."""
    lat = np.atleast_1d(lat); lon = np.atleast_1d(lon); hd = np.atleast_1d(hd)
    def mean_at(cross):
        a = AL[None, :]; dla, dlo = offsets(lat[:, None], hd[:, None], a, cross)
        i, j = ij(lat[:, None] + dla, lon[:, None] + dlo)
        ok = (i >= 0) & (i < img.shape[0]) & (j >= 0) & (j < img.shape[1])
        v = np.where(ok, img[np.clip(i, 0, img.shape[0] - 1), np.clip(j, 0, img.shape[1] - 1)], np.nan)
        return v
    seg = mean_at(0.0)
    fl = np.concatenate([mean_at(c) for c in (3, 4, 5, 6, -3, -4, -5, -6)], axis=1)
    f = np.nanmean(seg, 1) - np.nanmean(fl, 1)
    grad = np.abs(np.nanmean(np.concatenate([mean_at(c) for c in (3, 4, 5, 6)], 1), 1) - np.nanmean(np.concatenate([mean_at(c) for c in (-3, -4, -5, -6)], 1), 1))
    bad = np.isnan(seg).any(1) | (np.isnan(fl).mean(1) > 0.2)
    f[bad] = np.nan
    return f, grad

def random_segments(img, valid, n, latlim=(-15, 10)):
    out_la, out_lo = [], []
    while sum(map(len, out_la)) < n:
        la = rng.uniform(*latlim, 4 * n); lo = rng.uniform(82.5, 101.5, 4 * n)
        i, j = ij(la, lo); ok = valid[np.clip(i, 0, valid.shape[0] - 1), np.clip(j, 0, valid.shape[1] - 1)]
        out_la.append(la[ok]); out_lo.append(lo[ok])
    la = np.concatenate(out_la)[:n]; lo = np.concatenate(out_lo)[:n]
    return la, lo, rng.uniform(0, 360, n)

def g1(img, valid, A, nnull=20000, nshift=500):
    la, lo, hd = random_segments(img, valid, nnull)
    f0, g0 = filt(img, la, lo, hd); f0 = f0[np.isfinite(f0)]; mu, sd = float(np.mean(f0)), float(np.std(f0))
    g95 = float(np.nanpercentile(g0, 95))
    f, g = filt(img, A[:, 0], A[:, 1], A[:, 6]); z = (f - mu) / sd
    zmin = float(np.nanmin(z)); k = int(np.nanargmin(z))
    # shift null: whole posterior set displaced by 300-1500 km in a random direction (must stay in valid area)
    zs = []
    tries = 0
    while len(zs) < nshift and tries < 20 * nshift:
        tries += 1
        d = rng.uniform(300, 1500); b = rng.uniform(0, 360)
        dla, dlo = offsets(A[:, 0], np.full(len(A), b), d, 0)
        sla, slo = A[:, 0] + dla, A[:, 1] + dlo
        i, j = ij(sla, slo)
        inside = (i >= 0) & (i < img.shape[0]) & (j >= 0) & (j < img.shape[1])
        if inside.mean() < 0.95: continue
        okv = valid[np.clip(i, 0, img.shape[0] - 1), np.clip(j, 0, img.shape[1] - 1)] & inside
        if okv.mean() < 0.8: continue
        fs, _ = filt(img, sla[okv], slo[okv], A[okv, 6]); zs.append(np.nanmin((fs - mu) / sd))
    zs = np.array(zs)
    p = float((np.sum(zs <= zmin) + 1) / (len(zs) + 1))
    return dict(null_mu_dn=mu, null_sd_dn=sd, zmin=zmin, zmin_at=[float(A[k, 0]), float(A[k, 1]), float(A[k, 2]), float(A[k, 6])],
                zmin_grad_dn=float(g[k]), grad95_null=g95, p_shift=p, n_shift=int(len(zs)),
                shift_zmin_pct=[float(x) for x in np.percentile(zs, [1, 5, 50])],
                n_samples=int(np.isfinite(z).sum()), z_quantiles=[float(x) for x in np.nanpercentile(z, [0.1, 1, 50, 99])]), (mu, sd, zs)

if __name__ == '__main__':
    tir = load(T, 'tir').astype(float); vis = load(T, 'vis').astype(float); sm = load(T, 'samples')
    land = landmask(tir.shape); valid = (sm > 0) & ~land
    A = np.load(C + 'f15_scan_positions_2006.npz')['A']    # lat lon t_scan offnadir weight mode heading
    out = {'orbit': T, 'n_posterior_samples': int(len(A))}
    # ---- G3 cloud context
    i, j = ij(A[:, 0], A[:, 1]); v = tir[i, j]; w = A[:, 4] / A[:, 4].sum()
    out['G3'] = dict(tir_dn_pct=[float(x) for x in np.percentile(v, [5, 50, 95])],
                     frac_colder_260K=float(np.sum(w * (v < (260 - 190) / K_PER_DN))),
                     frac_colder_280K=float(np.sum(w * (v < (280 - 190) / K_PER_DN))),
                     scan_time_utc=[float(A[:, 2].min()), float(A[:, 2].max())])
    print('G3', out['G3'])
    # ---- G1
    r, (mu, sd, zs) = g1(tir, valid, A); out['G1'] = r; print('G1', r)
    thr = np.percentile(zs, 1)   # p=0.01 threshold on Zmin from the shift null
    # injection: detection probability of an injected contrail at a random posterior position
    inj = {}
    for dT in (0.5, 1.0, 2.0, 3.0):
        for wkm in (0.1, 0.5, 1.0):
            det = 0; N = 150
            for _ in range(N):
                s = A[rng.integers(len(A))]
                im = tir.copy()
                # effective amplitude at 2.7-km pixel scale: dT is defined AT the 2.7 km pixel scale (FREEZE), width
                # only sets the cross-profile (max(width, 2.7 km))
                sig = max(wkm, 2.7) / 2.355
                ii, jj = np.mgrid[-25:26, -25:26]
                cla, clo = s[0] + ii * DY, s[1] + jj * DX
                # distance of each cell to the segment behind the aircraft
                h = np.radians(s[6]); dn = (cla - s[0]) * KM_LAT; de = (clo - s[1]) * KM_LAT * np.cos(np.radians(s[0]))
                along = dn * np.cos(h) + de * np.sin(h); cross = -dn * np.sin(h) + de * np.cos(h)
                prof = np.exp(-0.5 * (cross / sig) ** 2) * ((along <= 0) & (along >= -15))
                i0, j0 = ij(np.array([s[0]]), np.array([s[1]]))
                sl = (slice(i0[0] - 25, i0[0] + 26), slice(j0[0] - 25, j0[0] + 26))
                if im[sl].shape != prof.shape: continue
                im[sl] = im[sl] - dT / K_PER_DN * prof
                f, _ = filt(im, s[0:1], s[1:2], s[6:7])
                det += ((f[0] - mu) / sd) <= thr
            inj[f'dT{dT}K_w{wkm}km'] = det / N
    out['G1_injection_detection_prob_at_p01'] = inj; out['G1_threshold_zmin_p01'] = float(thr)
    print('injection', inj)
    # ---- G2 vis point source
    vv = vis.copy(); vv[~valid] = np.nan
    med = ndi.median_filter(np.nan_to_num(vv, nan=np.nanmedian(vv)), size=21)
    res = vv - med
    s_ocean = res[valid & (np.abs(np.arange(vis.shape[0])[:, None] * DY + Y0) < 15)]
    mad = float(np.nanmedian(np.abs(s_ocean - np.nanmedian(s_ocean))) * 1.4826) or 1.0
    zmap = res / mad
    rr = int(30 / 0.93)
    def maxz(la, lo):
        out_ = []
        for a, b in zip(la, lo):
            i0, j0 = ij(np.array([a]), np.array([b]))
            sl = zmap[max(i0[0] - rr, 0):i0[0] + rr + 1, max(j0[0] - rr, 0):j0[0] + rr + 1]
            out_.append(np.nanmax(sl) if np.isfinite(sl).any() else np.nan)
        return np.array(out_)
    sub = A[::30]
    mz = maxz(sub[:, 0], sub[:, 1]); obs = float(np.nanmax(mz))
    shifts = []
    for _ in range(300):
        d = rng.uniform(300, 1500); b = rng.uniform(0, 360)
        dla, dlo = offsets(sub[:, 0], np.full(len(sub), b), d, 0)
        la, lo = sub[:, 0] + dla, sub[:, 1] + dlo
        i, j = ij(la, lo)
        ok = (i >= 0) & (i < vis.shape[0]) & (j >= 0) & (j < vis.shape[1])
        if ok.mean() < 0.95: continue
        okv = valid[np.clip(i, 0, vis.shape[0] - 1), np.clip(j, 0, vis.shape[1] - 1)] & ok
        if okv.mean() < 0.8: continue
        shifts.append(np.nanmax(maxz(la[okv], lo[okv])))
    shifts = np.array(shifts)
    k = int(np.nanargmax(mz))
    out['G2'] = dict(vis_mad_dn=mad, max_z_within_30km=obs, at=[float(sub[k, 0]), float(sub[k, 1])],
                     p_shift=float((np.sum(shifts >= obs) + 1) / (len(shifts) + 1)), n_shift=int(len(shifts)),
                     shift_pct=[float(x) for x in np.percentile(shifts, [50, 95, 99])])
    print('G2', out['G2'])
    json.dump(out, open('experiments/E14_imagery_exhaustion/f15_g1g2.json', 'w'), indent=1)
