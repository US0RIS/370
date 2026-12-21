"""Class-1 constellation: sampled ECEF tracks (unit position r, unit ground velocity v) on a 10-s grid, 27 Feb - 16 Mar 2014,
and scan-line crossing ("event") detection for moving or fixed ground points."""
import numpy as np, json, csv, os, sys, datetime as dt
sys.path.insert(0,'/home/user/370/experiments/E18_observation_gap')
from orbits import analytic, unit, along_cross, latlon, TH0, WE, R_E
from sgp4.api import Satrec, jday
HERE='/home/user/370/experiments/E18_observation_gap'
CACHE='/home/user/370/data/cache/e18'; os.makedirs(CACHE,exist_ok=True)
TGRID=np.arange(-8*86400,9*86400+1,10.0)
AQUA_LAG=180.0   # s, Aqua ~3 min behind GCOM-W1 on the same ground track (JAXA ISSFD-2012 control box 79.5-259.5 s; AMS 2013 'about 3 min')
# platform: (orbit source, half-swath km, instrument, night-light capable)
PLATFORMS={
 'SNPP':('imerg:SNPP',1520,'VIIRS',True),
 'Aqua':('imerg:GCOM-W1+lag',1165,'MODIS',False),
 'Terra':('tle:25994',1165,'MODIS',False),
 'TRMM':('imerg:TRMM',360,'VIRS',False),
 'F15':('dmsp:f15',1500,'OLS',True),'F16':('dmsp:f16',1500,'OLS',True),'F17':('dmsp:f17',1500,'OLS',True),'F18':('dmsp:f18',1500,'OLS',True),
}
def _tle_track(norad,t):
    rows=[r for r in csv.DictReader(open('/home/user/370/data/raw/tle/tle-2014-03_imaging_sats_gmkf.csv')) if r['norad_id']==norad]
    sats=[Satrec.twoline2rv(r['line1'],r['line2']) for r in rows]
    ep=np.array([(dt.datetime.fromisoformat(r['epoch_utc'].replace('Z',''))-dt.datetime(2014,3,7)).total_seconds() for r in rows])
    o=np.argsort(ep); ep=ep[o]; sats=[sats[i] for i in o]
    k=np.clip(np.searchsorted(ep,t),1,len(ep)-1); k=np.where(np.abs(t-ep[k-1])<np.abs(t-ep[k]),k-1,k)
    pos=np.zeros((len(t),3))
    jd=2456723.5+np.floor(t/86400); fr=(t%86400)/86400
    for j in np.unique(k):
        m=k==j; e,r,v=sats[j].sgp4_array(jd[m],fr[m]); pos[m]=r
    th=TH0+WE*t
    x=pos[:,0]*np.cos(th)+pos[:,1]*np.sin(th); y=-pos[:,0]*np.sin(th)+pos[:,1]*np.cos(th)
    r=np.c_[x,y,pos[:,2]]; r/=np.linalg.norm(r,axis=1,keepdims=True)
    v=np.gradient(r,t,axis=0); v-=np.sum(v*r,1,keepdims=True)*r; v/=np.linalg.norm(v,axis=1,keepdims=True)
    return r,v
def build(name):
    f=f"{CACHE}/track_{name.replace('/','-').replace(' ','_').replace('#','')}.npz"
    if os.path.exists(f): z=np.load(f); return z['r'],z['v']
    src=PLATFORMS[name][0]; t=TGRID
    if src.startswith('imerg:'):
        J=json.load(open(f'{HERE}/orbits_imerg_fit.json'))
        if src=='imerg:GCOM-W1+lag':
            p=J['GCOM-W1']['params']; r,v=analytic(p,t-AQUA_LAG)   # same ECEF ground track, delayed
            th=WE*AQUA_LAG  # rotate: position of GCOM at t-lag in ECEF frame of time t
            Rz=np.array([[np.cos(th),np.sin(th),0],[-np.sin(th),np.cos(th),0],[0,0,1]])
            # analytic() returns ECEF at its own time; a fixed ground track means NO extra rotation is needed
            pass
        else:
            key=src.split(':')[1]; p=J[key]['params']; r,v=analytic(p,t)
            if key=='TRMM': pass
    elif src.startswith('dmsp:'):
        p=json.load(open(f'{HERE}/orbits_dmsp_fit.json'))[src.split(':')[1]]['params']; r,v=analytic(p,t)
    elif src.startswith('tle:'):
        r,v=_tle_track(src.split(':')[1],t)
    np.savez(f,r=r.astype(np.float32),v=v.astype(np.float32)); return r,v
def add_mhs():
    J=json.load(open(f'{HERE}/orbits_imerg_fit.json'))
    for k in sorted(J):
        if k.startswith('MHS_'):
            nm=J[k].get('assigned', k)
            PLATFORMS[nm]=(f'imerg:{k}',1450,'AVHRR',False)
add_mhs()
_TR={}
def track(name,t):
    if name not in _TR: _TR[name]=build(name)
    r,v=_TR[name]; x=(np.asarray(t)-TGRID[0])/10.0; i=np.clip(np.floor(x).astype(int),0,len(TGRID)-2); w=(x-i)[...,None]
    rr=r[i]*(1-w)+r[i+1]*w; vv=v[i]*(1-w)+v[i+1]*w
    return rr/np.linalg.norm(rr,axis=-1,keepdims=True), vv/np.linalg.norm(vv,axis=-1,keepdims=True)
def events(name,t,u):
    """t: (T,) times (s), u: (T,N,3) or (N,3) ground unit vectors. Returns list of (path index, event time, cross km)."""
    H=PLATFORMS[name][1]; r,v=track(name,t)
    if u.ndim==2: u=np.broadcast_to(u[None],(len(t),)+u.shape)
    a,c,cosd=along_cross(r[:,None,:],v[:,None,:],u)
    s=(a[:-1]>0)&(a[1:]<=0)&(np.abs(c[:-1])<=H)&(cosd[:-1]>0.5)
    ti,ni=np.nonzero(s)
    f=a[ti,ni]/(a[ti,ni]-a[ti+1,ni]); te=t[ti]+f*(t[ti+1]-t[ti])
    return ni,te,c[ti,ni]
