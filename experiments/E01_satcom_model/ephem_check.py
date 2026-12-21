"""Independent check: ATSB Table-4 Inmarsat-3F1 ECEF ephemeris vs. SGP4 propagation of the 2014-03-07 TLE."""
import numpy as np, pandas as pd
from sgp4.api import Satrec, jday
from skyfield.api import load, EarthSatellite
ts=load.timescale()
l1="1 23839U 96020A   14066.96754476 -.00000012  00000-0  10000-3 0  2628"
l2="2 23839   1.6371  73.1994 0005326 270.3614 234.8362  1.00274124 65669"
sat=EarthSatellite(l1,l2,'I3F1',ts)
atsb=pd.read_csv('data/raw/inmarsat3f1/atsb_jun2014_table4_satellite_ecef_sladen.csv')
atsb.columns=['t','x','y','z','vx','vy','vz']
from skyfield.framelib import itrs
print(' time     dpos_km   |dv| m/s   (ATSB - SGP4/ITRS)')
for _,r in atsb.iterrows():
    hh,mm,_s=map(int,r.t.split(':')); day=8 if hh<12 else 7
    t=ts.utc(2014,3,day,hh,mm)
    p,v=sat.at(t).frame_xyz_and_velocity(itrs)
    pk=p.km; vk=v.km_per_s
    d=np.array([r.x,r.y,r.z])-pk; dv=np.array([r.vx,r.vy,r.vz])-vk
    print(f' {r.t}  {np.linalg.norm(d):7.1f}  {np.linalg.norm(dv)*1000:7.2f}   d=({d[0]:.1f},{d[1]:.1f},{d[2]:.1f})')
