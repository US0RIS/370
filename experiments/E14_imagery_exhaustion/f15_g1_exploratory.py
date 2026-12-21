"""EXPLORATORY (NOT pre-registered; written after G1 was run and found to have zero injection power because the
null is dominated by cloud texture).  Same segment filter as G1, but restricted to CLEAR segments: flank pixels
warmer than 280 K-equivalent DN and flank standard deviation <= 2 DN.  Null, shift-null and injections are recomputed
under the same restriction, so the look-elsewhere correction is still internal.  Reported separately from G1."""
import json, sys, numpy as np
sys.path.insert(0, 'experiments/E14_imagery_exhaustion')
import f15_g1g2 as G
rng = np.random.default_rng(7)

def flank_stats(img, la, lo, hd):
    vals = []
    for c in (3, 4, 5, 6, -3, -4, -5, -6):
        dla, dlo = G.offsets(la[:, None], hd[:, None], G.AL[None, :], c)
        i, j = G.ij(la[:, None] + dla, lo[:, None] + dlo)
        i = np.clip(i, 0, img.shape[0] - 1); j = np.clip(j, 0, img.shape[1] - 1); vals.append(img[i, j])
    v = np.concatenate(vals, 1); return v.mean(1), v.std(1)

def clear(img, la, lo, hd):
    m, s = flank_stats(img, la, lo, hd)
    return (m > (280 - 190) / G.K_PER_DN) & (s <= 2.0)

if __name__ == '__main__':
    tir = G.load(G.T, 'tir').astype(float); sm = G.load(G.T, 'samples')
    valid = (sm > 0) & ~G.landmask(tir.shape)
    A = np.load(G.C + 'f15_scan_positions_2006.npz')['A']
    la, lo, hd = G.random_segments(tir, valid, 60000)
    ok = clear(tir, la, lo, hd); f0, _ = G.filt(tir, la[ok], lo[ok], hd[ok]); f0 = f0[np.isfinite(f0)]
    mu, sd = float(f0.mean()), float(f0.std())
    okA = clear(tir, A[:, 0], A[:, 1], A[:, 6]); Ac = A[okA]
    f, _ = G.filt(tir, Ac[:, 0], Ac[:, 1], Ac[:, 6]); z = (f - mu) / sd
    zmin = float(np.nanmin(z)); k = int(np.nanargmin(z))
    zs = []
    while len(zs) < 500:
        d = rng.uniform(300, 1500); b = rng.uniform(0, 360)
        dla, dlo = G.offsets(Ac[:, 0], np.full(len(Ac), b), d, 0); sla, slo = Ac[:, 0] + dla, Ac[:, 1] + dlo
        i, j = G.ij(sla, slo); ins = (i >= 0) & (i < tir.shape[0]) & (j >= 0) & (j < tir.shape[1])
        if ins.mean() < 0.95: continue
        okv = ins & valid[np.clip(i, 0, tir.shape[0] - 1), np.clip(j, 0, tir.shape[1] - 1)]
        okv &= clear(tir, sla, slo, Ac[:, 6])
        if okv.sum() < 0.5 * len(Ac): continue
        fs, _ = G.filt(tir, sla[okv], slo[okv], Ac[okv, 6]); zs.append(np.nanmin((fs - mu) / sd))
    zs = np.array(zs); thr = float(np.percentile(zs, 1))
    # injection power (same as G1 injection but clear segments only)
    inj = {}
    for dT in (0.5, 1.0, 1.5, 2.0, 3.0):
        det = 0; N = 300
        for _ in range(N):
            s = Ac[rng.integers(len(Ac))]; im = tir.copy()
            ii, jj = np.mgrid[-25:26, -25:26]; cla, clo = s[0] + ii * G.DY, s[1] + jj * G.DX
            h = np.radians(s[6]); dn = (cla - s[0]) * G.KM_LAT; de = (clo - s[1]) * G.KM_LAT * np.cos(np.radians(s[0]))
            along = dn * np.cos(h) + de * np.sin(h); cross = -dn * np.sin(h) + de * np.cos(h)
            prof = np.exp(-0.5 * (cross / (2.7 / 2.355)) ** 2) * ((along <= 0) & (along >= -15))
            i0, j0 = G.ij(np.array([s[0]]), np.array([s[1]]))
            sl = (slice(i0[0] - 25, i0[0] + 26), slice(j0[0] - 25, j0[0] + 26))
            if im[sl].shape != prof.shape: continue
            im[sl] -= dT / G.K_PER_DN * prof
            fi, _ = G.filt(im, s[0:1], s[1:2], s[6:7]); det += ((fi[0] - mu) / sd) <= thr
        inj[f'dT{dT}K'] = det / N
    out = dict(label='EXPLORATORY (post hoc), clear-segment restriction', null_mu_dn=mu, null_sd_dn=sd,
               n_clear_null=int(len(f0)), frac_posterior_clear=float(A[okA, 4].sum() / A[:, 4].sum()), n_clear_posterior=int(len(Ac)),
               zmin=zmin, zmin_at=[float(x) for x in Ac[k, [0, 1, 2, 6]]], p_shift=float((np.sum(zs <= zmin) + 1) / (len(zs) + 1)),
               threshold_p01=thr, injection_detection_prob=inj, z_quantiles=[float(x) for x in np.nanpercentile(z, [0.1, 1, 50])])
    print(out); json.dump(out, open('experiments/E14_imagery_exhaustion/f15_g1_exploratory.json', 'w'), indent=1)
