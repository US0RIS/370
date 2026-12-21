"""Orbit models for the 2014 class-1 constellation (no historical TLEs for weather satellites are reachable).
Analytic circular orbit with J2 nodal regression, fitted to (a) IMERG swath observation times (SNPP, GCOM-W1->Aqua,
NOAA-18/19, MetOp-A/B, TRMM) or (b) NASA SPDF DMSP SSJ 1-s ephemeris (F16/F17/F18). Terra: Space-Track TLEs (D008) + SGP4.
Time t: seconds since 2014-03-07 00:00 UTC. Spherical Earth (R=6371 km) throughout; adequate for 700-1500 km half-swaths."""
import numpy as np, json, os, csv, datetime as dt
from scipy.optimize import least_squares
R_E=6371.0; WE=7.2921150e-5; J2=1.08263e-3; MU=398600.4418; REQ=6378.137
JD0=2456723.5
def gmst0():
    d=JD0-2451545.0; T=d/36525
    return np.radians((280.46061837+360.98564736629*d+0.000387933*T*T)%360)
TH0=gmst0()
def omdot(udot,inc):
    a=(MU/udot**2)**(1/3)
    return -1.5*J2*(REQ/a)**2*udot*np.cos(inc)
def analytic(p,t):
    """p=(Om0,u0,udot,inc) -> unit position (ECEF) and unit ground-velocity direction (ECEF, perpendicular to r)."""
    Om0,u0,udot,inc=p; t=np.asarray(t,float)
    Om=Om0+omdot(udot,inc)*t; u=u0+udot*t; th=TH0+WE*t
    L=Om-th  # ECEF node longitude
    cu,su,cL,sL,ci,si=np.cos(u),np.sin(u),np.cos(L),np.sin(L),np.cos(inc),np.sin(inc)
    r=np.stack([cL*cu-sL*su*ci, sL*cu+cL*su*ci, su*si],-1)
    # derivative wrt u (dominant) plus earth rotation/precession via dL/dt
    dLdt=omdot(udot,inc)-WE
    dru=np.stack([-cL*su-sL*cu*ci, -sL*su+cL*cu*ci, cu*si],-1)
    drL=np.stack([-sL*cu-cL*su*ci, cL*cu-sL*su*ci, np.zeros_like(u)],-1)
    v=dru*udot+drL*dLdt
    v=v-np.sum(v*r,-1,keepdims=True)*r; v/=np.linalg.norm(v,axis=-1,keepdims=True)
    return r,v
def unit(lat,lon):
    la,lo=np.radians(lat),np.radians(lon)
    return np.stack([np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)],-1)
def latlon(r):
    return np.degrees(np.arcsin(np.clip(r[...,2],-1,1))),np.degrees(np.arctan2(r[...,1],r[...,0]))
def along_cross(r,v,u):
    """along-track (km, + = ahead of satellite) and cross-track (km) of ground point(s) u relative to sat (r,v)."""
    n=np.cross(r,v)
    a=R_E*np.arctan2(np.sum(u*v,-1),np.sum(u*r,-1)); c=R_E*np.arcsin(np.clip(np.sum(u*n,-1),-1,1))
    return a,c,np.sum(u*r,-1)
# ---------------- fitting to IMERG cells ----------------
def hough(t,lat,lon,udot,inc,H,ngrid=180,maxn=4000,rng=np.random.default_rng(0),along_tol=300.0,Rc=0.0):
    k=rng.choice(len(t),min(maxn,len(t)),replace=False); t,u=t[k],unit(lat[k],lon[k])
    best=(-1,None)
    Oms=np.linspace(0,2*np.pi,ngrid,endpoint=False)
    for O in Oms:
        us=np.linspace(0,2*np.pi,ngrid,endpoint=False)
        r,v=analytic((O,us[:,None],udot,inc),t[None,:])
        a,c,cosd=along_cross(r,v,u[None])
        if Rc: a=a-np.sqrt(np.maximum(Rc**2-c**2,0.0))
        sc=((np.abs(a)<along_tol)&(np.abs(c)<H)&(cosd>0)).sum(1)
        j=np.argmax(sc)
        if sc[j]>best[0]: best=(sc[j],(O,us[j]))
    return best
def refine(p0,t,lat,lon,H,free_inc=False,offset=False,sel=600.0):
    u=unit(lat,lon); inc0=p0[3]
    def model(x):
        p=(x[0],x[1],x[2]*1e-3, x[3] if free_inc else inc0)
        r,v=analytic(p,t); a,c,cosd=along_cross(r,v,u)
        if offset: a=a-np.sqrt(np.maximum(x[-1]**2-c**2,0.0))   # conical scanner: footprint on a forward arc of radius Rc
        return a,c,cosd
    x=[p0[0],p0[1],p0[2]*1e3]+([inc0] if free_inc else [])+([offset] if offset else [])
    for it in range(4):
        a,c,cosd=model(x); m=(np.abs(a)<sel)&(np.abs(c)<H+150)&(cosd>0)
        sol=least_squares(lambda xx: model(xx)[0][m],x,loss='soft_l1',f_scale=150.0,x_scale=[1e-4,1e-4,1e-6]+([1e-4] if free_inc else [])+([10] if offset else []))
        x=list(sol.x); sel=max(300.0,sel*0.7)
    a,c,cosd=model(x); m=(np.abs(a)<400)&(np.abs(c)<H+150)&(cosd>0)
    p=(x[0],x[1],x[2]*1e-3,x[3] if free_inc else inc0)
    return p,(x[-1] if offset else 0.0),m,a[m]
