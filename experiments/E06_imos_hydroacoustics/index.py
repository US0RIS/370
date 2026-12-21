"""Write recordings.csv (exact drift-corrected recording windows) and summarise duty cycle / gaps per station & period."""
import csv, numpy as np, collections
from common import *
rows = load_index()
with open(f"{HERE}/recordings.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["sid", "file", "utc_start", "utc_end", "dur_s", "overload", "period"])
    for r in rows: w.writerow([r["sid"], r["file"] + ".DAT", iso(r["utc_start"]), iso(r["utc_end"]), f"{r['dur']:.3f}", int(r["overload"]), r["period"]])
summ = collections.defaultdict(list)
for r in rows: summ[(r["sid"], r["period"])].append(r)
print("sid   period     nfiles  rec_h  first_start              last_end                 start-phase(mm:ss mod 15min) med  gaps>16min")
for (sid, per), L in sorted(summ.items()):
    st = np.array([r["utc_start"] for r in L]); en = np.array([r["utc_end"] for r in L])
    ph = np.median(st % 900); gaps = np.diff(st); big = (gaps > 960).sum()
    print(f"{sid}  {per:9s} {len(L):6d} {sum(r['dur'] for r in L)/3600:6.2f}  {iso(st.min())}  {iso(en.max())}  {int(ph//60):02d}:{ph%60:05.2f}  {big}  overload={sum(r['overload'] for r in L)}")
# target-night window list, 00:00-03:00 8 Mar, per station
print("\nRecording windows 8 Mar 00:00-02:30 UTC (drift-corrected):")
for sid in ["3315", "3376", "3250"]:
    w = [f"{hms(r['utc_start'])}-{hms(r['utc_end'])}" for r in rows if r["sid"] == sid and T("2014-03-08 00:00:00") - 60 <= r["utc_start"] < T("2014-03-08 02:30:00")]
    print(sid, " ".join(w))
