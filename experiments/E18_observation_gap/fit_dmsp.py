"""Fit the analytic orbit to DMSP F16/F17/F18 SSJ 1-s geocentric ephemeris (NASA SPDF). Fit: 1, 7, 15 Mar; validate: 4, 8, 10 Mar."""
import numpy as np, cdflib, json, sys, glob
sys.path.insert(0,'/home/user/370/experiments/E18_observation_gap')
from orbits import *
from scipy.optimize import least_squares
E='/home/user/370/data/cache/dmsp_eph'
def load(f,step=30):
    c=cdflib.CDF(f); t=np.array(cdflib.cdfepoch.to_datetime(c.varget('Epoch')),dtype='datetime64[ms]')
    t=(t-np.datetime64('2014-03-07T00:00'))/np.timedelta64(1,'s')
    la=c.varget('SC_GEOCENTRIC_LAT'); lo=c.varget('SC_GEOCENTRIC_LON')
    return t[::step],la[::step],lo[::step]
def files(s,days):
    out=[]
    for d in days:
        out.append(f'{E}/{s}.cdf' if d=='07' else f'{E}/mar2014/dmsp-{s}_ssj_precipitating-electrons-ions_201403{d}_v1.1.2.cdf')
    return out
res={}
for s,inc0,per in (('f16',99.0,101.8),('f17',98.8,101.9),('f18',98.9,101.9)):
    T,LA,LO=map(np.concatenate,zip(*[load(f) for f in files(s,['01','07','15'])]))
    u=unit(LA,LO)
    # initial guess from 7 Mar: node and phase from the first ascending equator crossing
    d7=(T>=0)&(T<86400); t7,la7,lo7=T[d7],LA[d7],LO[d7]
    k=np.nonzero((la7[:-1]<0)&(la7[1:]>=0))[0][0]
    tn=t7[k]; lon_n=np.radians(lo7[k])
    udot=2*np.pi/(per*60); inc=np.radians(inc0)
    Om0=lon_n+TH0+WE*tn-omdot(udot,inc)*tn; u0=-udot*tn
    def resid(x,T=T,u=u):
        r,v=analytic((x[0],x[1],x[2]*1e-3,x[3]),T); a,c,_=along_cross(r,v,u); return np.r_[a,c]
    x=[Om0,u0,udot*1e3,inc]
    # first fit on day 7 only, then all fit days
    sol=least_squares(lambda x: resid(x,T[d7],u[d7]),x,x_scale=[1e-4,1e-4,1e-7,1e-4]); x=sol.x
    sol=least_squares(resid,x,x_scale=[1e-4,1e-4,1e-7,1e-4]); x=sol.x
    rf=resid(x).reshape(2,-1)
    val={}
    for d in ('04','08','10'):
        t,la,lo=load(files(s,[d])[0]); a,c=resid(x,t,unit(la,lo)).reshape(2,-1)
        val[d]=dict(along_rms_km=float(np.sqrt(np.mean(a**2))),along_max_km=float(np.abs(a).max()),cross_rms_km=float(np.sqrt(np.mean(c**2))),
                    dt_rms_s=float(np.sqrt(np.mean(a**2))/(R_E*x[2]*1e-3)))
    p=[float(x[0]),float(x[1]),float(x[2]*1e-3),float(x[3])]
    t0=((np.pi-p[1])%(2*np.pi))/p[2]; rn,_=analytic(p,np.array([t0])); _,lon=latlon(rn)
    res[s]=dict(params=p,period_min=2*np.pi/p[2]/60,inc_deg=float(np.degrees(p[3])),fit_rms_along_km=float(np.sqrt(np.mean(rf[0]**2))),
               fit_rms_cross_km=float(np.sqrt(np.mean(rf[1]**2))),validation=val,LTDN_h=float((t0/3600+lon[0]/15)%24))
    print(s,json.dumps(res[s]))
json.dump(res,open('/home/user/370/experiments/E18_observation_gap/orbits_dmsp_fit.json','w'),indent=1)
