"""E10: where is the post-null posterior mass? Splits the BASE posterior into 'inside some searched layer (i.e. missed)'
and 'outside all searched layers', by latitude band and by descent scenario; saves the BASE particles."""
import sys, json, numpy as np
sys.path.insert(0, 'experiments/E10_search_posterior')
import fold
D = fold.load(True); V = fold.VARIANTS[0]; assert V['name'] == 'BASE'
P = fold.particles(D, V, M=150000, seed=0); pn, cov = fold.null_likelihood(P['lat'], P['lon'], V); w = pn / pn.sum()
out = {}
for a, b in [(-90, -39.5), (-39.5, -36), (-36, -33), (-33, -30), (-30, -25), (-25, 0)]:
    k = (P['lat'] >= a) & (P['lat'] < b)
    out[f'{a}..{b}'] = dict(in_coverage_missed=round(float(np.sum(w * k * cov)), 3), outside_coverage=round(float(np.sum(w * k * ~cov)), 3))
out['glide_share_pre'] = round(float(P['glide'].mean()), 3); out['glide_share_post'] = round(float(np.sum(w * P['glide'])), 3)
out['outside_coverage_unpiloted_post'] = round(float(np.sum(w * ~cov * ~P['glide'])), 3)
print(json.dumps(out, indent=1)); json.dump(out, open('experiments/E10_search_posterior/out/breakdown_BASE.json', 'w'), indent=1)
np.savez_compressed('experiments/E10_search_posterior/out/posterior_BASE_particles.npz', lat=P['lat'].astype(np.float32), lon=P['lon'].astype(np.float32),
                    w_post=w.astype(np.float32), glide=P['glide'], mode=P['mode'])
