"""Distance from end points to the nearest point where each searched layer stops excluding (POD * C_conv <= 0.5),
using the engine's own convolved coverage grids (obs/coverage.py, ADR-9). Gives the 'glide beyond the search width'
relaxation in NM, and the sonar-miss probability needed (1 - POD * C) if the aircraft is inside.

usage: python coverage_geometry.py  [lat lon ...]   (default: E05 VIIRS-route end points + E21 witnesses if present)
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e21lib as L
from mh370engine.obs.coverage import get_grid, LAYERS, LAT1, LON0, G
from mh370engine.analysis.reachability import gc_km

LAYS = ['p2', 'bf14', 'oi18', 'oi25', 'oi26']


def analyse(lat, lon, thr=0.5, strict=False):
    out = {'lat': lat, 'lon': lon}
    grid = get_grid(layers=LAYS)
    pmiss = 1.0
    excl_any = np.zeros_like(grid.fields['p2'], bool)
    for k in LAYS:
        f = grid.fields[k]; pod = 1.0 if strict else LAYERS[k]['pod']
        c = float(grid.value(k, np.array([lat]), np.array([lon]))[0])
        excl = (pod * f) > thr
        excl_any |= excl
        pmiss *= (1 - pod * c)
        out[k] = {'C_conv': c, 'pod': pod, 'excluded_here': bool(pod * c > thr)}
    # nearest non-excluded cell (all layers jointly) within a 400 km box
    iy0 = int((LAT1 - lat) / G); ix0 = int((lon - LON0) / G)
    r = 400
    a0, a1 = max(iy0 - r, 0), min(iy0 + r, excl_any.shape[0]); b0, b1 = max(ix0 - r, 0), min(ix0 + r, excl_any.shape[1])
    sub = excl_any[a0:a1, b0:b1]
    yy, xx = np.nonzero(~sub)
    la = LAT1 - (a0 + yy + 0.5) * G; lo = LON0 + (b0 + xx + 0.5) * G
    d = gc_km(lat, lon, la, lo)
    j = int(np.argmin(d)) if len(d) else None
    out['joint_P_not_detected_all_layers'] = pmiss
    out['nearest_unexcluded_km'] = float(d[j]) if j is not None else None
    out['nearest_unexcluded_nm'] = float(d[j] / 1.852) if j is not None else None
    out['nearest_unexcluded_pt'] = [float(la[j]), float(lo[j])] if j is not None else None
    # P2 only
    sub2 = ((1.0 if strict else LAYERS['p2']['pod']) * grid.fields['p2'][a0:a1, b0:b1]) > thr
    yy, xx = np.nonzero(~sub2); la2 = LAT1 - (a0 + yy + 0.5) * G; lo2 = LON0 + (b0 + xx + 0.5) * G
    d2 = gc_km(lat, lon, la2, lo2); j2 = int(np.argmin(d2))
    out['nearest_outside_p2_km'] = float(d2[j2]); out['nearest_outside_p2_nm'] = float(d2[j2] / 1.852)
    out['nearest_outside_p2_pt'] = [float(la2[j2]), float(lo2[j2])]
    return out


if __name__ == '__main__':
    pts = [('E05 Ulich-Bodin CTT 185.84 end (37.36S 89.53E)', -37.36, 89.53),
           ('E05 raw LNAV FL410 end', -37.38, 89.46), ('E05 parallax LNAV FL260 end', -37.78, 88.69)]
    a = sys.argv[1:]
    if a: pts = [(f'pt{i}', float(a[2 * i]), float(a[2 * i + 1])) for i in range(len(a) // 2)]
    res = []
    for nm, la, lo in pts:
        r = analyse(la, lo); r['name'] = nm; res.append(r)
        print(json.dumps(r, indent=1))
    if not a: L.jdump(res, os.path.join(L.OUT, 'coverage_geometry.json'))
