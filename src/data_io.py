"""Loaders for the Inmarsat SU log, ATSB satellite tables and ADS-B (paths relative to repo root)."""
import csv, io, numpy as np, pandas as pd
from satcom import Ephemeris

T0 = pd.Timestamp('2014-03-07 00:00:00')

def _secs(datestr, timestr):
    d = datestr.strip(); t = timestr.strip()
    day = int(d.split('/')[0])
    parts = t.replace('.', ':', 1).split(':') if t.count(':') < 2 else t.split(':')
    if len(parts) < 3: parts = parts + ['0']
    hh, mm, ss = parts[:3]
    return (day - 7) * 86400 + int(hh) * 3600 + int(mm) * 60 + float(ss)

def load_su_log():
    rows = []
    for fn, off in [('data/raw/inmarsat_pretakeoff_BigDataMalaysia.csv', 0), ('data/raw/inmarsat_posttakeoff_BigDataMalaysia.csv', 1)]:
        t = open(fn, newline='').read().replace('\r\n', '\n').replace('\r', '\n')
        for x in csv.reader(io.StringIO(t)):
            x = [s.strip() for s in x]
            if len(x) < 10 or not x[0][:1].isdigit() or not x[1][:1].isdigit():
                continue
            if off == 1:  # post-takeoff file has an Annotation column
                x = x[:2] + x[3:]
            if len(x) < 10: continue
            date, tm, chan, region, ges, cu, ctype, sutype, bfo, bto = x[:10]
            # some C-channel rows have fields merged; skip those (no BTO)
            try: bfo_v = float(bfo) if bfo else np.nan
            except ValueError: bfo_v = np.nan
            try: bto_v = float(bto) if bto else np.nan
            except ValueError: bto_v = np.nan
            rows.append(dict(t=_secs(date, tm), time=tm, channel=chan, ctype=ctype, su=sutype, bfo=bfo_v, bto=bto_v))
    d = pd.DataFrame(rows).drop_duplicates(subset=['t', 'channel', 'su']).sort_values('t').reset_index(drop=True)
    return d

def load_atsb_ephemeris():
    a = pd.read_csv('data/raw/inmarsat3f1/atsb_jun2014_table4_satellite_ecef_sladen.csv')
    a.columns = ['t', 'x', 'y', 'z', 'vx', 'vy', 'vz']
    secs = []
    for s in a.t:
        hh, mm, ss = map(int, s.split(':')); secs.append(hh * 3600 + mm * 60 + ss + (86400 if hh < 12 else 0))
    return Ephemeris(secs, a[['x', 'y', 'z']].values * 1e3, a[['vx', 'vy', 'vz']].values * 1e3)

def load_sgp4_ephemeris(step=60.0, t_start=15*3600, t_end=26*3600):
    """Independent ephemeris from the 2014-03-07 TLE (SGP4 -> ITRS)."""
    from skyfield.api import load, EarthSatellite
    from skyfield.framelib import itrs
    ts = load.timescale()
    sat = EarthSatellite("1 23839U 96020A   14066.96754476 -.00000012  00000-0  10000-3 0  2628",
                         "2 23839   1.6371  73.1994 0005326 270.3614 234.8362  1.00274124 65669", 'I3F1', ts)
    tt = np.arange(t_start, t_end + step, step)
    t = ts.utc(2014, 3, 7, 0, 0, tt)
    p, v = sat.at(t).frame_xyz_and_velocity(itrs)
    return Ephemeris(tt, p.m.T, v.m_per_s.T)

def load_afc_table():
    a = pd.read_csv('data/raw/inmarsat3f1/atsb_jun2014_table4_sat_afc_bfo_sladen.csv')
    a.columns = ['t', 'f']
    secs = [int(s[:2]) * 3600 + int(s[3:5]) * 60 + (86400 if int(s[:2]) < 12 else 0) for s in a.t]
    return np.array(secs, float), a.f.values.astype(float)

def load_adsb():
    a = pd.read_csv('data/raw/adsb/sladen_all-combined.csv')
    a['t'] = a.time - pd.Timestamp('2014-03-07').timestamp()
    return a
