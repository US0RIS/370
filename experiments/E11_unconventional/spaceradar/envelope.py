"""Space-time envelope of MH370 after the last radar fix, in three nested versions:
 A  E02 posterior paths 19:41-00:19 (LNAV/CTT/CTH, evidence weights), 60 s grid
 B  pre-19:41 connectors: 18:22:12 radar (6.5N 96.5E) -> each A start point (straight, uniform speed) and
    radar -> Ulich-Bodin pixel (18:55:37, 5.3686N 94.1292E) -> A start point
 C  model-light ring envelope: 0.25 deg grid points at 10.7 km whose model BTO is within TOL of the BTO linearly
    interpolated between handshakes (18:28:06 ... 00:19:29), reachable from the radar fix at <= 520 kt GS.
Times: seconds since 2014-03-07 00:00 UTC."""
import sys, numpy as np
sys.path.insert(0,'/home/user/370/src')
REPO='/home/user/370'
W={'LNAV':0.5641,'CTT':0.3883,'CTH':0.0475}
RADAR=(18*3600+22*60+12, 6.5, 96.5)
PIXEL=(18*3600+55*60+37, 5.3686, 94.1292)
def env_A(step=60.0):
    T=[];LA=[];LO=[];WT=[]
    for m,w in W.items():
        d=np.load(f'{REPO}/experiments/E02_path_ensemble/out/{m}_samples.npz')
        t=d['times']; tg=np.arange(t[0],t[-1]+1,step)
        la=np.array([np.interp(tg,t,d['lat'][:,j]) for j in range(d['lat'].shape[1])]).T
        lo=np.array([np.interp(tg,t,d['lon'][:,j]) for j in range(d['lon'].shape[1])]).T
        T.append(tg); LA.append(la); LO.append(lo); WT.append(np.full(la.shape[1],w/la.shape[1]))
    return T,LA,LO,WT
def env_B(step=60.0):
    T,LA,LO,WT=env_A()
    out=[]
    for tg,la,lo,wt in zip(T,LA,LO,WT):
        t1=tg[0]; tt=np.arange(RADAR[0],t1,step)
        f=((tt-RADAR[0])/(t1-RADAR[0]))[:,None]
        out.append(('direct',tt,RADAR[1]+f*(la[0]-RADAR[1]),RADAR[2]+f*(lo[0]-RADAR[2]),wt))
        # via pixel
        la_p=np.where(tt[:,None]<=PIXEL[0], RADAR[1]+(tt[:,None]-RADAR[0])/(PIXEL[0]-RADAR[0])*(PIXEL[1]-RADAR[1]),
                      PIXEL[1]+(tt[:,None]-PIXEL[0])/(t1-PIXEL[0])*(la[0]-PIXEL[1]))
        lo_p=np.where(tt[:,None]<=PIXEL[0], RADAR[2]+(tt[:,None]-RADAR[0])/(PIXEL[0]-RADAR[0])*(PIXEL[2]-RADAR[2]),
                      PIXEL[2]+(tt[:,None]-PIXEL[0])/(t1-PIXEL[0])*(lo[0]-PIXEL[2]))
        out.append(('via_pixel',tt,la_p,lo_p,wt))
    return out
def env_C(step=300.0, tol=300.0, vmax_kt=520.0, res=0.25):
    from satcom import bto_model, geodetic_to_ecef
    from data_io import load_atsb_ephemeris
    import os; cwd=os.getcwd(); os.chdir(REPO); eph=load_atsb_ephemeris(); os.chdir(cwd)
    hms=lambda h,m,s,d=0: d*86400+h*3600+m*60+s
    ARCS=[(hms(18,28,6),12500),(hms(19,41,2.906),11500),(hms(20,41,4.904),11740),(hms(21,41,26.905),12780),
          (hms(22,41,21.906),14540),(hms(0,10,59.928,1),18040),(hms(0,19,29.416,1),18400)]
    ta=np.array([a[0] for a in ARCS]); ba=np.array([a[1] for a in ARCS],float)
    lat=np.arange(-50,50.01,res); lon=np.arange(60,140.01,res); LA,LO=np.meshgrid(lat,lon,indexing='ij')
    r=geodetic_to_ecef(LA.ravel(),LO.ravel(),10700.0)
    from orbitfit import gcdist
    drad=gcdist(RADAR[1],RADAR[2],LA.ravel(),LO.ravel())
    res_t=[];res_pts=[]
    for t in np.arange(hms(18,28,6),hms(0,19,29,1)+1,step):
        b=np.interp(t,ta,ba)
        m=bto_model(np.full(len(r),t),r,eph,-495679.0)
        ok=(np.abs(m-b)<tol)&(drad<=vmax_kt*1.852*(t-RADAR[0])/3600.0)
        res_t.append(t); res_pts.append(np.c_[LA.ravel()[ok],LO.ravel()[ok]])
    return res_t,res_pts
