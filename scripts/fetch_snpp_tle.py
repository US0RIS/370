"""Suomi NPP (NORAD 37849) element set for 2014-03-07 and the satellite position at the VIIRS scan time.

Status (2026-12-21, from the engine build environment): NOT OBTAINED.
  * celestrak.org: not reachable through this environment's network policy (and CelesTrak serves current, not
    historical, elements);
  * www.space-track.org: reachable but needs an account (set SPACETRACK_USER / SPACETRACK_PASSWORD to use it);
  * the Hugging Face mirror of the Space-Track history (juliensimon/space-track-tle-history) now answers 401 (gated);
  * data/raw/tle/tle-2014-03_imaging_sats_gmkf.csv does not contain 37849.
Until a TLE is available the VIIRS model uses the published viewing geometry (mh370engine/obs/viirs.py).

    SPACETRACK_USER=... SPACETRACK_PASSWORD=... python scripts/fetch_snpp_tle.py
writes data/raw/tle/snpp_37849_20140307.txt and prints the ECEF position at 2014-03-07T18:55:37Z (pass it to
ViirsModel(sat_ecef=...) or registry meta sat_ecef). Credentials are read from the environment only.
"""
import os, sys, json
import urllib.request, urllib.parse, http.cookiejar

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
OUT = os.path.join(ROOT, 'data/raw/tle/snpp_37849_20140307.txt')
Q = ('https://www.space-track.org/basicspacedata/query/class/gp_history/NORAD_CAT_ID/37849/'
     'EPOCH/2014-03-06--2014-03-08/orderby/EPOCH asc/format/tle')


def fetch():
    u, p = os.environ.get('SPACETRACK_USER'), os.environ.get('SPACETRACK_PASSWORD')
    if not (u and p):
        sys.exit('SPACETRACK_USER / SPACETRACK_PASSWORD not set: cannot query space-track.org (see module docstring)')
    cj = http.cookiejar.CookieJar()
    op = urllib.request.build_opener(urllib.request.HTTPCookieProcessor(cj))
    op.open('https://www.space-track.org/ajaxauth/login', urllib.parse.urlencode({'identity': u, 'password': p}).encode())
    txt = op.open(Q.replace(' ', '%20')).read().decode()
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    open(OUT, 'w').write(txt)
    return txt


def position(tle_text, when=(2014, 3, 7, 18, 55, 37.0)):
    from skyfield.api import load, EarthSatellite
    from skyfield.framelib import itrs
    lines = [l for l in tle_text.splitlines() if l.startswith(('1 ', '2 '))]
    ts = load.timescale(); t = ts.utc(*when)
    best = None
    for i in range(0, len(lines) - 1, 2):
        s = EarthSatellite(lines[i], lines[i + 1], 'SNPP', ts)
        dt = abs(s.epoch.tt - t.tt)
        if best is None or dt < best[0]:
            best = (dt, s)
    p = best[1].at(t).frame_xyz(itrs).m
    return p.tolist(), best[0] * 24


if __name__ == '__main__':
    txt = open(OUT).read() if os.path.exists(OUT) else fetch()
    pos, age_h = position(txt)
    print(json.dumps({'sat_ecef_m': pos, 'element_age_h': age_h}))
