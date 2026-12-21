"""Does the pre-pixel route (18:22-18:55) reach the pixel on the SAME true track that fits the post-pixel arcs (~185.85 deg)?
Refit the route family with final_trk fixed at values 182-194 deg and report chi2 (satcom + pixel)."""
import sys, json; sys.argv = ['x']; sys.path.insert(0, 'experiments/E05_viirs_pixel_consistency'); sys.path.insert(0, 'src')
import numpy as np, sensitivity as s
r = json.load(open('experiments/E05_viirs_pixel_consistency/results_sensitivity.json'))
start = dict(s.NOMINAL); start.update(r['best_with_pixel']['params'])
out = {}
for trk in [182, 184, 185.85, 188, 190, 192, 194]:
    p, v = s.fit(start, fixed=dict(final_trk=trk))
    o = s.predict(p); c = s.chi2(o)
    out[trk] = dict(total=round(v, 2), satcom=round(float(c['satcom'][0]), 2), miss_km=round(float(o['pix_miss_km'][0]), 2),
                    t_turn=round(p['t_turn'] - s.hms(18, 0, 0), 0), mach=round(p['mach'], 3), fl=round(p['fl']))
    print(trk, out[trk], flush=True)
json.dump(out, open('experiments/E05_viirs_pixel_consistency/results_track_continuity.json', 'w'), indent=1)
