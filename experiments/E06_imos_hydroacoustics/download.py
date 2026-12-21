"""Download IMOS raw .DAT files (public bucket s3://imos-data) for the target and control nights.
Target night: 2014-03-07 18:00 -> 03-08 06:00 UTC. 08 Mar 00:00-10:00 and 09 Mar 00:00-10:00 come from MH370.zip
(Curtin curated subset, incl. 2nd Perth Canyon logger 3315); everything else from per-day folders.
File names are hex Unix times of file opening by the (drifting) instrument clock; selection uses that with +-2 min slack."""
import os, re, sys, subprocess, concurrent.futures as cf, datetime as dt, urllib.request
BASE = "https://imos-data.s3.amazonaws.com/"
CACHE = os.path.join(os.path.dirname(__file__), "../../data/cache/imos/raw")
DEPS = {"3376": "PAPCA/3376", "3250": "PAKIM/3250"}
# UTC hour intervals to fetch from day folders (start, end) as datetimes
def T(s): return dt.datetime.strptime(s, "%Y-%m-%d %H:%M").replace(tzinfo=dt.timezone.utc)
INTERVALS = [(T("2014-03-04 18:00"), T("2014-03-05 06:00")),
             (T("2014-03-05 18:00"), T("2014-03-06 06:00")),
             (T("2014-03-06 18:00"), T("2014-03-07 06:00")),
             (T("2014-03-07 18:00"), T("2014-03-08 00:00")),   # target, first half (second half in MH370.zip)
             (T("2014-03-08 10:00"), T("2014-03-08 18:00")),   # daytime between zip blocks (not used as control night, but fills 8 Mar gap)
             (T("2014-03-09 18:00"), T("2014-03-10 06:00")),
             (T("2014-03-10 18:00"), T("2014-03-11 06:00"))]
def list_day(dep, day):
    url = f"{BASE}?list-type=2&prefix=IMOS/ANMN/Acoustic/{dep}/{day}/raw/"
    t = urllib.request.urlopen(url).read().decode()
    return re.findall(r"<Key>([^<]*\.DAT)</Key>", t)
def want(key):
    h = os.path.basename(key)[:8]
    t = dt.datetime.fromtimestamp(int(h, 16), dt.timezone.utc)
    return any(a - dt.timedelta(minutes=2) <= t < b - dt.timedelta(minutes=2) for a, b in INTERVALS)
def fetch(key, out):
    if os.path.exists(out) and os.path.getsize(out) > 3_000_000: return 0
    subprocess.run(["curl", "-s", "-f", "-o", out + ".part", BASE + key], check=True)
    os.rename(out + ".part", out); return os.path.getsize(out)
if __name__ == "__main__":
    jobs = []
    days = sorted({(a + dt.timedelta(hours=h)).strftime("%Y%m%d") for a, b in INTERVALS for h in range(0, int((b - a).total_seconds() // 3600) + 1)})
    for sid, dep in DEPS.items():
        os.makedirs(f"{CACHE}/{sid}", exist_ok=True)
        for d in days:
            for k in list_day(dep, d):
                if want(k): jobs.append((k, f"{CACHE}/{sid}/{os.path.basename(k)}"))
    print(len(jobs), "files")
    with cf.ThreadPoolExecutor(8) as ex: tot = sum(ex.map(lambda j: fetch(*j), jobs))
    print("downloaded bytes", tot)
