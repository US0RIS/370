"""Positive-control earthquakes for E19, selected by rule from the Global CMT monthly catalog (NDK files for Feb-Apr
2014, mirrored in github.com/kasra-hosseini/obspyDMT obspyDMT/gcmt_catalog/NEW_MONTHLY/; copies and SHA-256 in
data/cache/seismic_e19/catalog/).  No USGS/ISC/EMSC/GEOFON event service is reachable (proxy 403).
Rule (fixed before fetching any control waveform): PDE/catalog depth <= 35 km, 50 S <= lat <= 3 S, 55 E <= lon <= 120 E,
origin Feb-Apr 2014.  Hypocentre and origin time from the PDE/SWEQ line; Mw from the GCMT scalar moment."""
import os, math
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + "/../..")
CAT = f"{ROOT}/data/cache/seismic_e19/catalog"

def parse(fn):
    L = open(fn).read().splitlines(); out = []
    for i in range(0, len(L) - 4, 5):
        a = L[i]; d, t = a[5:15], a[16:26]; la, lo, z = float(a[27:33]), float(a[34:41]), float(a[42:47])
        exp = int(L[i + 3][:2]); m0 = float(L[i + 4].split()[10]) * 10 ** exp
        mw = 2 / 3 * (math.log10(m0) - 16.1)
        out.append(dict(src=a[:4], date=d.replace("/", "-"), time=t.strip(), lat=la, lon=lo, depth=z, mw=round(mw, 2), region=a[56:].strip(),
                        cmt=L[i + 1].split()[0]))
    return out

def events():
    ev = []
    for m in ("feb14", "mar14", "apr14"):
        for e in parse(f"{CAT}/{m}.ndk"):
            if e["depth"] <= 35 and -50 <= e["lat"] <= -3 and 55 <= e["lon"] <= 120: ev.append(e)
    from obspy import UTCDateTime
    for e in ev:
        t0 = UTCDateTime(f"{e['date']}T{e['time']}")
        e["origin"] = str(t0); e["id"] = t0.strftime("%Y%m%dT%H%M")
        e["t0_fetch"] = (t0 - 15 * 60).strftime("%Y-%m-%dT%H:%M:%S"); e["t1_fetch"] = (t0 + 100 * 60).strftime("%Y-%m-%dT%H:%M:%S")
    return ev

EVENTS = events()
if __name__ == "__main__":
    for e in EVENTS: print(e["id"], e["lat"], e["lon"], e["depth"], e["mw"], e["region"], e["cmt"])
