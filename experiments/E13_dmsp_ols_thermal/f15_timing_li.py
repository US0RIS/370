"""Timing of the DMSP F15 OLS night orbit from EOG's per-pixel modelled illuminance layer (.li): EOG computes it from the
solar (and lunar) geometry AT THE OBSERVATION TIME of each pixel, so it must be a single-valued function of solar
elevation. Unknown: time offset tau of the descending node. For each tau, compute every sampled pixel's solar elevation
at its observation time t = t_node + (u(lat') - pi)/(2 pi) * P, where lat' is the pixel's along-track latitude
(scan lines are ~perpendicular to the ground track), fit ln(li) = poly6(el), and take the tau minimising the residual.
Validation: the next orbit (21:48 file) must give t_node + 102 min; and the solution must be unique and sharp."""
import sys, json, numpy as np, rasterio
sys.path.insert(0, 'experiments/E13_dmsp_ols_thermal')
from f15_timing import sun_el, nadir_track, I, P, B, T0

def pixels(o, step=40):
    with rasterio.open(B + f'F1520140307{o}.night.OIS.li.co.tif') as r:
        a = r.read(1, out_shape=(r.height // step, r.width // step)); tr = r.transform * r.transform.scale(r.width / a.shape[1], r.height / a.shape[0])
    lat = tr.f + (np.arange(a.shape[0]) + .5) * tr.e; lon = tr.c + (np.arange(a.shape[1]) + .5) * tr.a
    LO, LA = np.meshgrid(lon, lat)
    m = a > 1e-24          # keep values well above the floor (twilight-dominated)
    return LA[m], LO[m], np.log(a[m])

def along_track_lat(la, lo, track):
    """project a pixel onto the nadir track: nadir point with the closest great-circle distance (scan line ~ normal)."""
    tl, tn = track[:, 0], track[:, 1]
    d = np.hypot((la[:, None] - tl[None]) , (lo[:, None] - tn[None]) * np.cos(np.radians(la[:, None])))
    return tl[np.argmin(d, 1)]

def solve(o):
    la, lo, y = pixels(o); tr = np.array(nadir_track(o))
    lat_al = along_track_lat(la, lo, tr)
    u = np.pi - np.arcsin(np.clip(np.sin(np.radians(lat_al)) / np.sin(I), -1, 1))
    dt = (u - np.pi) / (2 * np.pi) * P
    t_file = T0 + int(o[:2]) * 3600 + int(o[2:]) * 60
    taus = np.arange(t_file - 3 * 3600, t_file + 3 * 3600, 30.0); rms = []
    for tn in taus:
        el = sun_el(tn + dt, la, lo)
        c = np.polyfit(el, y, 6); rms.append(np.sqrt(np.mean((np.polyval(c, el) - y) ** 2)))
    rms = np.array(rms); k = int(np.argmin(rms))
    # refine
    fine = np.arange(taus[k] - 60, taus[k] + 60, 5.0); rf = []
    for tn in fine:
        el = sun_el(tn + dt, la, lo); c = np.polyfit(el, y, 6); rf.append(np.sqrt(np.mean((np.polyval(c, el) - y) ** 2)))
    tn = fine[int(np.argmin(rf))]
    return dict(orbit=o, n_pix=int(la.size), t_desc_node=float(tn - T0), rms_min=float(min(rf)),
                rms_profile=[(float(t - T0), float(r)) for t, r in zip(taus[::10], rms[::10])]), tr

out = {}
for o in ('2006', '2148'):
    r, tr = solve(o); out[o] = r
    t = r['t_desc_node']; print(o, 'desc node %02d:%02d:%02d' % (t // 3600, t % 3600 // 60, t % 60), 'rms %.3f' % r['rms_min'], 'n', r['n_pix'])
    print('   rms profile (every 5 min):', ' '.join('%.2f' % v for _, v in r['rms_profile']))
print('node spacing (min):', (out['2148']['t_desc_node'] - out['2006']['t_desc_node']) / 60)
json.dump(out, open('experiments/E13_dmsp_ols_thermal/f15_timing_li.json', 'w'), indent=1)
