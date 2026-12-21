"""Exhaustive two-leg path search 18:28:06 (on BTO arc, within reach of 18:22 radar fix) -> pixel at 18:55:37.
Leg 1: track T1 for duration d1; Leg 2: straight to pixel. Constant ground speed GS over both legs (must close
exactly). Vertical speed vs at 18:40 is a free parameter. Score 18:40 C-channel BFOs (88, 90 Hz; sigma 7)
and report the best fit and the vertical speed needed, as function of GS."""
import sys; sys.path.insert(0,'src')
import numpy as np
from satcom import *
from data_io import load_atsb_ephemeris
from flight import gc_bearing, gc_dest
eph=load_atsb_ephemeris(); hms=lambda h,m,s:h*3600+m*60+s
BFO_BIAS=150.0; R=6371000.0
t28=hms(18,28,5.904); tp=hms(18,55,37.06); T=tp-t28
afc=lambda t: np.interp(t,[hms(18,25,0),hms(19,41,0)],[10.7,-0.5])
def dist(a,b,c,d):
    p1,p2=np.radians(a),np.radians(c); dl=np.radians(d-b)
    return R*np.arccos(np.clip(np.sin(p1)*np.sin(p2)+np.cos(p1)*np.cos(p2)*np.cos(dl),-1,1))
OBS=[(hms(18,39,55.354),88),(hms(18,40,56.354),90)]
def bfo(t,lat,lon,trk,gs,vs):
    r,v,vh=aircraft_state(lat,lon,10668.,trk,gs,vs)
    return bfo_up_and_comp(t,r,v,vh,eph)-F_DOWN/C*range_rate_ges(t,eph)+afc(t)+BFO_BIAS
for plat,plon,name in [(5.3572,94.2083,'pixel (parallax-corrected)'),(5.3686,94.1292,'pixel (raw)')]:
  print('==',name)
  for gs_kt in [250,300,350,400,450,480,500]:
    gs=gs_kt*0.514444; L=gs*T
    best=None
    for slat in np.arange(6.0,6.81,0.1):
      slon=np.interp(slat,[6.0,6.5,7.0],[95.961,95.898,95.828])
      if dist(6.5,96.5,slat,slon)/354>gs*1.15: continue   # must be reachable from 18:22 fix
      for T1 in np.arange(0,360,2.0):
        # find d1 so that d1 + dist(turnpoint, pixel) = L
        d1s=np.linspace(0,L,400); la,lo=gc_dest(slat,slon,T1,d1s); tot=d1s+dist(la,lo,plat,plon)
        k=np.where(np.diff(np.sign(tot-L))!=0)[0]
        for kk in k[:1]:
          d1=d1s[kk]; la1,lo1=la[kk],lo[kk]; T2=gc_bearing(la1,lo1,plat,plon)
          res=[]
          for t,o in OBS:
            s=gs*(t-t28)
            if s<=d1: la_,lo_=gc_dest(slat,slon,T1,s); trk=T1
            else: la_,lo_=gc_dest(la1,lo1,T2,s-d1); trk=T2
            res.append((t,o,la_,lo_,trk))
          # best vertical speed (common to both) by least squares: BFO linear in vs
          b0=np.array([bfo(t,la_,lo_,trk,gs,0.0) for t,o,la_,lo_,trk in res])
          b1=np.array([bfo(t,la_,lo_,trk,gs,1.0) for t,o,la_,lo_,trk in res])-b0
          ob=np.array([o for t,o,*_ in res]); vs=np.sum((ob-b0)*b1)/np.sum(b1**2)
          chi_level=np.sum(((ob-b0)/7)**2); chi_vs=np.sum(((ob-b0-vs*b1)/7)**2)
          cand=(chi_level,slat,T1,d1/1000,float(T2),vs*196.85,chi_vs,res[0][4])
          if best is None or cand[0]<best[0]: best=cand
    if best: print(f' GS {gs_kt} kt: best LEVEL chi2={best[0]:.1f} (start {best[1]:.1f}N, leg1 trk {best[2]:.0f} for {best[3]:.0f} km, leg2 trk {best[4]%360:.0f}); track@18:40={best[7]%360:.0f}')
    else: print(f' GS {gs_kt} kt: no closed path')
