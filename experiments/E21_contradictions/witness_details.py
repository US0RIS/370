"""Post-MEFE displacement (km/NM) and speed/altitude profile of every feasible test witness (tests/*.json)."""
import glob, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e21lib as L
from mh370engine.solver.program import Program
from run_tests import TESTS

out = {}
for f in sorted(glob.glob(os.path.join(L.OUT, 'tests', '*.json'))):
    d = json.load(open(f))
    if d['verdict'] != 'feasible': continue
    groups, skind, pkw, note = TESTS[d['name']]
    pb = L.make_problem(groups, **pkw)
    prog_d = d['best']['program']
    prog = Program.from_dicts([prog_d], max(pb.space.max_events, len(prog_d['events'])))
    r = pb.evaluate(prog, pb.space.T, [], want_hist=True)
    h = r.hist
    te = float(h.t_exhaust[0])
    s = h.at(np.array([te]))
    la_m, lo_m = float(s['lat'][0, 0]), float(s['lon'][0, 0])
    km = float(L.R.gc_km(la_m, lo_m, float(h.lat[-1, 0]), float(h.lon[-1, 0])))
    mach = prog_d['leg0']['spd_param']
    out[d['name']] = {'mefe_pos': [la_m, lo_m], 'end': [float(h.lat[-1, 0]), float(h.lon[-1, 0])], 'post_mefe_km': km,
                      'post_mefe_nm': km / 1.852, 'speed_mode': prog_d['leg0']['spd_mode'], 'speed_param': mach,
                      'lat_mode': prog_d['leg0']['lat_mode'], 'FOB': prog_d['start']['fuel'], 'nuisance': prog_d['nuisance'],
                      'events': d['best']['events'], 'FL1941': d['best']['alt_ft_1941'] / 100}
    print(d['name'], f"MEFE at {la_m:.2f},{lo_m:.2f} -> end {h.lat[-1,0]:.2f},{h.lon[-1,0]:.2f}: {km:.0f} km ({km/1.852:.0f} NM);",
          prog_d['leg0']['lat_mode'], prog_d['leg0']['spd_mode'], round(mach, 3), 'FOB', round(prog_d['start']['fuel']))
L.jdump(out, os.path.join(L.OUT, 'witness_details.json'))
