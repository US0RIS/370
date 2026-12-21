"""Fetch E19 waveforms and responses from EarthScope FDSN (service.earthscope.org), anonymous.
Full days 7, 8, 9 March 2014 for every station in stations.py, plus positive-control windows (controls.py EVENTS).
Writes data/cache/seismic_e19/{wf,ctl,resp}/ and download_log.csv (one row per request: HTTP code, bytes)."""
import os, sys, csv, subprocess, concurrent.futures as cf
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + "/../..")
sys.path.insert(0, HERE)
from stations import STATIONS, sid
from controls import EVENTS
C = f"{ROOT}/data/cache/seismic_e19"
DS = "https://service.earthscope.org/fdsnws/dataselect/1/query"
ST = "https://service.earthscope.org/fdsnws/station/1/query"
DAYS = ["2014-03-07", "2014-03-08", "2014-03-09"]

def get(url, out):
    if os.path.exists(out) and os.path.getsize(out) > 0: return out, "cached", os.path.getsize(out)
    r = subprocess.run(["curl", "-s", "-m", "600", "-o", out + ".part", "-w", "%{http_code}", url], capture_output=True, text=True)
    code = r.stdout.strip()
    if code == "200": os.rename(out + ".part", out); return out, code, os.path.getsize(out)
    if os.path.exists(out + ".part"): os.remove(out + ".part")
    return out, code, 0

def jobs():
    for s in STATIONS:
        n, st, lo, ch = s[:4]; loc = lo if lo else "--"
        for d in DAYS:
            e = d[:-2] + "%02d" % (int(d[-2:]) + 1)
            yield (f"{DS}?net={n}&sta={st}&loc={loc}&cha={ch}&start={d}T00:00:00&end={e}T00:00:00", f"{C}/wf/{sid(s)}.{d.replace('-', '')}.mseed")
        yield (f"{ST}?net={n}&sta={st}&loc={loc}&cha={ch}&start=2014-03-08T00:00:00&end=2014-03-09T00:00:00&level=response",
               f"{C}/resp/{sid(s)}.xml")
        for ev in EVENTS:
            yield (f"{DS}?net={n}&sta={st}&loc={loc}&cha={ch}&start={ev['t0_fetch']}&end={ev['t1_fetch']}",
                   f"{C}/ctl/{sid(s)}.{ev['id']}.mseed")

if __name__ == "__main__":
    for d in ("wf", "ctl", "resp"): os.makedirs(f"{C}/{d}", exist_ok=True)
    J = list(jobs()); print(len(J), "requests", flush=True)
    with cf.ThreadPoolExecutor(4) as ex, open(f"{HERE}/download_log.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["file", "http", "bytes", "url"])
        for (out, code, nb), (url, _) in zip(ex.map(lambda j: get(j[0], j[1]), J), J):
            w.writerow([os.path.relpath(out, ROOT), code, nb, url]); f.flush()
            if code not in ("200", "cached"): print(code, out, flush=True)
    print("done")
