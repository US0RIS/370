"""Arrival-time windows of a 00:19:30-00:21 UTC impact at the IMOS Perth Canyon (3376) and Kimberley (3250) loggers
vs. their recording schedule (300 s every 900 s, from the raw-file header: 'Sample Rate 06000 Duration 300', first
8 Mar windows starting 00:20:01 UTC at Perth Canyon and 00:30:01 UTC at Kimberley - i.e. offset by 5 min). Great-circle range / effective SOFAR speed 1.480-1.490 km/s.
Candidate end points are illustrative points along the 7th arc (approximate), not fitted positions."""
import math

def gc_km(a, b):
    la1, lo1, la2, lo2 = map(math.radians, (*a, *b))
    d = math.acos(min(1, math.sin(la1)*math.sin(la2) + math.cos(la1)*math.cos(la2)*math.cos(lo2-lo1)))
    return 6371.0 * d

stations = {"PerthCanyon_3376": (-31.842, 115.014), "Kimberley_3250": (-15.483, 121.251), "HA01_CapeLeeuwin(approx)": (-34.9, 114.1)}
cands = {"arc~25.5S": (-25.5, 101.0), "arc~30S": (-30.0, 97.5), "arc~33S": (-33.0, 95.3), "arc~35S": (-35.0, 92.8), "arc~38S": (-38.0, 88.5)}
t0_min = 19.5  # minutes after 00:00 UTC (impact ~00:19:30-00:21)
# recording windows (minutes after 00:00 UTC) read from raw-file headers: Perth Canyon 00:20:01, Kimberley 00:30:01 (both 300 s / 900 s)
sched = {"PerthCanyon_3376": 5, "Kimberley_3250": 0, "HA01_CapeLeeuwin(approx)": None}
for s, sp in stations.items():
    print("==", s)
    off = sched[s]
    windows = [(-1e9, 1e9)] if off is None else [(off + 15*k, off + 5 + 15*k) for k in range(12)]
    for c, cp in cands.items():
        r = gc_km(sp, cp)
        t_lo = t0_min + r / 1.490 / 60; t_hi = t0_min + 1.5 + r / 1.480 / 60
        cov = any(a <= t_lo <= b or a <= t_hi <= b or (t_lo <= a and t_hi >= b) for a, b in windows)
        hm = lambda m: f"{int(m//60):02d}:{int(m%60):02d}:{int(round((m%1)*60))%60:02d}"
        print(f"  {c:10s} range {r:6.0f} km  arrival {hm(t_lo)}-{hm(t_hi)} UTC  inside a recording window: {cov}")
print("HA01 is continuous (IMS). Implosion sequences last tens of minutes, so 1-3 windows are always covered.")
