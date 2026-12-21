"""Run the frozen E06 detector (detect.run_file, detect.classify) on Portland 3274 features.
Writes recordings.csv, detections_open.csv and SEALED_detections_blind_0800-0300.csv (8 Mar 00:00-03:00 UTC,
written but not read until FREEZE.md is committed)."""
import glob, os, csv, numpy as np
from p_common import *
import detect as D
from common import T, iso, period   # E06 period labels: TARGET 7-8 Mar 18-06, controls 4-5,5-6,6-7,8-9,9-10,10-11
BLIND = (T("2014-03-08 00:00:00"), T("2014-03-08 03:00:00"))
rows = []
for p in sorted(glob.glob(f"{FEAT}/*.npz")):
    d = np.load(p); t0 = float(d["utc_start"]); dur = float(d["nsamp"])/float(d["fs"])
    rows.append(dict(sid="3274", file=os.path.basename(p)[:-4], utc_start=t0, utc_end=t0+dur, dur=dur, overload=bool(d["overload"]), period=period(t0+dur/2), path=p))
with open(f"{HERE}/recordings.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["sid", "file", "utc_start", "utc_end", "dur_s", "overload", "period"])
    for r in rows: w.writerow([r["sid"], r["file"]+".DAT", iso(r["utc_start"]), iso(r["utc_end"]), f"{r['dur']:.3f}", int(r["overload"]), r["period"]])
op, bl = [], []
for r in rows:
    d = np.load(r["path"])
    for e in D.run_file(d):
        rec = dict(sid=r["sid"], site="POR", file=r["file"], period=r["period"], utc_on=r["utc_start"]+e["t_on"], utc_pk=r["utc_start"]+e["t_pk"],
                   iso_pk=iso(r["utc_start"]+e["t_pk"]), cls=D.classify(e), **e)
        (bl if BLIND[0] <= rec["utc_pk"] < BLIND[1] else op).append(rec)
keys = D.FIELDS + [k for k in op[0] if k not in D.FIELDS]
for name, L in (("detections_open.csv", op), ("SEALED_detections_blind_0800-0300.csv", bl)):
    with open(f"{HERE}/{name}", "w", newline="") as f:
        w = csv.DictWriter(f, keys); w.writeheader()
        for x in L: w.writerow({k: (f"{v:.3f}" if isinstance(v, float) else v) for k, v in x.items()})
print("files", len(rows), "open", len(op), "sealed (not inspected)", len(bl))
