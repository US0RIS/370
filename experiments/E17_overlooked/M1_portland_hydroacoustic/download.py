"""Download IMOS Portland (PAPOR deployment 3274, Curtin logger E41, -38.537 141.248, 159 m) raw .DAT files
for the same target/control nights as E06 (18:00-06:00 UTC, 4-11 Mar 2014) plus calibration files.
Public bucket s3://imos-data, anonymous HTTPS. Deployment 3275 (second Portland logger) has no files in the bucket."""
import os, re, subprocess, concurrent.futures as cf, datetime as dt, urllib.request
BASE = "https://imos-data.s3.amazonaws.com/"
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../data/cache/imos"))
OUT = f"{ROOT}/raw/3274"; CAL = f"{ROOT}/cal3274"
def T(s): return dt.datetime.strptime(s, "%Y-%m-%d %H:%M").replace(tzinfo=dt.timezone.utc)
INTERVALS = [(T(f"2014-03-{d:02d} 18:00"), T(f"2014-03-{d+1:02d} 06:00")) for d in range(4, 11)]
def list_day(day):
    t = urllib.request.urlopen(f"{BASE}?list-type=2&prefix=IMOS/ANMN/Acoustic/PAPOR/3274/{day}/raw/").read().decode()
    return re.findall(r"<Key>([^<]*\.DAT)</Key>", t)
def want(key):
    t = dt.datetime.fromtimestamp(int(os.path.basename(key)[:8], 16), dt.timezone.utc)
    return any(a - dt.timedelta(minutes=2) <= t < b - dt.timedelta(minutes=2) for a, b in INTERVALS)
def fetch(key, out):
    if os.path.exists(out) and os.path.getsize(out) > 3_000_000: return 0
    subprocess.run(["curl", "-s", "-f", "-o", out + ".part", BASE + key], check=True)
    os.rename(out + ".part", out); return os.path.getsize(out)
if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True); os.makedirs(CAL, exist_ok=True)
    for k in ["IMOS/ANMN/Acoustic/PAPOR/3274/extras/calibration_raw/54E49F6D.DAT",
              "IMOS/ANMN/Acoustic/PAPOR/3274/extras/t3274_calibration.csv"]:
        fetch(k, f"{CAL}/{os.path.basename(k)}") if k.endswith("DAT") else subprocess.run(["curl", "-s", "-f", "-o", f"{CAL}/{os.path.basename(k)}", BASE + k], check=True)
    days = sorted({(a + dt.timedelta(hours=h)).strftime("%Y%m%d") for a, b in INTERVALS for h in range(13)})
    jobs = [(k, f"{OUT}/{os.path.basename(k)}") for d in days for k in list_day(d) if want(k)]
    print(len(jobs), "files")
    with cf.ThreadPoolExecutor(8) as ex: tot = sum(ex.map(lambda j: fetch(*j), jobs))
    print("downloaded bytes", tot)
