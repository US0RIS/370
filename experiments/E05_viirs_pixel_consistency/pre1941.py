"""Segment check 18:22 radar -> 18:28 BTO arc -> 18:40 C-channel BFO -> 18:55:37 pixel."""
import sys; sys.path.insert(0,'src')
import numpy as np
from satcom import *
from data_io import load_atsb_ephemeris, load_sgp4_ephemeris
from flight import gc_bearing
eph=load_atsb_ephemeris()
hms=lambda h,m,s:h*3600+m*60+s
BTO_BIAS=-495679.0; BFO_BIAS=150.0
R=6371.0
def dist(a,b,c,d):
    p1,p2=np.radians(a),np.radians(c); dl=np.radians(d-b)
    return R*np.arccos(np.clip(np.sin(p1)*np.sin(p2)+np.cos(p1)*np.cos(p2)*np.cos(dl),-1,1))
# 1) 18:28 arc: points along airway N571 extension (bearing ~ 296 from MEKAR 6.5N 96.5E) and generally
t28=hms(18,28,5.904)
print('18:28:06 BTO obs 12500; arc points (lat,lon) with BTO=12500 at FL350:')
arc=[]
for lat in np.arange(4,9.01,0.5):
    lo=np.linspace(85,105,20001); b=bto_model(t28,geodetic_to_ecef(np.full_like(lo,lat),lo,10668),eph,BTO_BIAS)
    j=np.argmin(abs(b-12500)); arc.append((lat,lo[j]))
    print('  %.1f %.3f'%(lat,lo[j]))
# 18:22:12 at ~6.5N 96.5E (Ashton) -> to the arc in 354 s
print('distance MEKAR(6.5,96.5) to 18:28 arc points & required GS (kt) for 354 s:')
for lat,lon in arc:
    d=dist(6.5,96.5,lat,lon); print('  arc %.1f,%.2f  d=%.0f km  GS=%.0f kt'%(lat,lon,d,d/354*3600/1.852))
# 2) pixel reachability from 18:28 arc point
plat,plon=5.3572,94.2083
print('from 18:28 arc point to pixel (1651 s):')
for lat,lon in arc:
    d=dist(lat,lon,plat,plon); print('  arc %.1f,%.2f  d=%.0f km  GS=%.0f kt  brg=%.0f'%(lat,lon,d,d/(hms(18,55,37)-t28)*3600/1.852,gc_bearing(lat,lon,plat,plon)))
# 3) 18:40 C-channel BFO for straight constant-speed flight between an 18:28 point and the pixel
afc=lambda t: np.interp(t,[hms(18,25,0),hms(19,41,0)],[10.7,-0.5])
for lat,lon in arc:
    for tt,obs in [(hms(18,39,55.354),88),(hms(18,40,56.354),90)]:
        f=(tt-t28)/(hms(18,55,37)-t28)
        la=lat+f*(plat-lat); lo=lon+f*(plon-lon)
        brg=gc_bearing(lat,lon,plat,plon); gs=dist(lat,lon,plat,plon)/(hms(18,55,37)-t28)*1000
        r,v,vh=aircraft_state(la,lo,10668,brg,gs,0.0)
        pred=bfo_up_and_comp(tt,r,v,vh,eph)-F_DOWN/C*range_rate_ges(tt,eph)+afc(tt)+BFO_BIAS
        if tt<hms(18,40,0): print('  start %.1f,%.2f -> pixel: BFO@18:40 pred %.1f obs %d (level flight); '%(lat,lon,pred,obs),end='')
        else: print('pred %.1f obs %d'%(pred,obs))
