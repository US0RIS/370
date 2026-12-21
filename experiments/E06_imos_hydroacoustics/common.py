"""Shared helpers: recording index, period labels, geometry."""
import os, glob, math, numpy as np, datetime as dt, csv
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../data/cache/imos"))
HERE = os.path.dirname(os.path.abspath(__file__))
UTC = dt.timezone.utc
def T(s): return dt.datetime.strptime(s, "%Y-%m-%d %H:%M:%S").replace(tzinfo=UTC).timestamp()
def iso(t): return dt.datetime.fromtimestamp(t, UTC).strftime("%Y-%m-%d %H:%M:%S.%f")[:-3]
def hms(t): return dt.datetime.fromtimestamp(t, UTC).strftime("%H:%M:%S")
TARGET = (T("2014-03-07 18:00:00"), T("2014-03-08 06:00:00"))
CONTROLS = {f"C{d:02d}-{d+1:02d}": (T(f"2014-03-{d:02d} 18:00:00"), T(f"2014-03-{d+1:02d} 06:00:00")) for d in (4, 5, 6, 8, 9, 10)}
def period(t):
    if TARGET[0] <= t < TARGET[1]: return "TARGET"
    for k, (a, b) in CONTROLS.items():
        if a <= t < b: return k
    return "other"
SITE = {"3376": "PC", "3315": "PC", "3250": "KIM"}
STA = {"3376": (-(31 + 50.530/60), 115 + 0.824/60), "3315": (-(31 + 52.033/60), 115 + 0.068/60), "3250": (-(15 + 29.002/60), 121 + 15.060/60),
       "HA01": (-34.89, 114.15)}  # HA01 approximate (not used for data)
def gc_km(a, b):
    la1, lo1, la2, lo2 = map(math.radians, (*a, *b))
    c = math.sin(la1)*math.sin(la2) + math.cos(la1)*math.cos(la2)*math.cos(lo2-lo1)
    return 6371.0 * math.acos(max(-1, min(1, c)))
def azimuth(a, b):
    la1, lo1, la2, lo2 = map(math.radians, (*a, *b))
    y = math.sin(lo2-lo1)*math.cos(la2); x = math.cos(la1)*math.sin(la2) - math.sin(la1)*math.cos(la2)*math.cos(lo2-lo1)
    return (math.degrees(math.atan2(y, x)) + 360) % 360
def load_index():
    rows = []
    for sid in ["3376", "3315", "3250"]:
        for p in sorted(glob.glob(f"{ROOT}/features/{sid}/*.npz")):
            d = np.load(p)
            t0 = float(d["utc_start"]); dur = float(d["nsamp"]) / float(d["fs"])
            rows.append(dict(sid=sid, site=SITE[sid], file=os.path.basename(p)[:-4], utc_start=t0, utc_end=t0 + dur, dur=dur,
                             overload=bool(d["overload"]), period=period(t0 + dur/2), path=p))
    rows.sort(key=lambda r: (r["sid"], r["utc_start"]))
    return rows
