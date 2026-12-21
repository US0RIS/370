"""F15 orbit from CSU SSM/I FCDR V02 spacecraft sub-points (s3://noaa-cdr-microwave-imager-brit-temp-csu-pds; E14 route).
Fit on 1, 7, 15 Mar 2014; validate on 10 Mar (held out)."""
import numpy as np, glob, json, sys, netCDF4 as N
sys.path.insert(0,'/home/user/370/experiments/E18_observation_gap')
from orbits import *
from scipy.optimize import least_squares
def load(files,step=10):
    T=[];LA=[];LO=[]
    for f in sorted(files):
        d=N.Dataset(f); t=d['scan_time_lores']; tt=N.num2date(t[:],t.units,only_use_cftime_datetimes=False)
        s=(np.array(tt,dtype='datetime64[ms]')-np.datetime64('2014-03-07T00:00'))/np.timedelta64(1,'s')
        T.append(s[::step]); LA.append(np.asarray(d['spacecraft_lat_lores'][:],float)[::step]); LO.append(np.asarray(d['spacecraft_lon_lores'][:],float)[::step])
    t=np.concatenate(T); o=np.argsort(t); t,i=np.unique(t[o],return_index=True)
    return t,np.concatenate(LA)[o][i],np.concatenate(LO)[o][i]
A='/home/user/370/data/cache/e18/ssmi_f15'; B7='/home/user/370/data/cache/e14/ssmi'
fit_files=glob.glob(f'{A}/*D20140301*')+glob.glob(f'{B7}/*F15_D20140307*')+glob.glob(f'{A}/*D20140315*')
T,LA,LO=load(fit_files); u=unit(LA,LO)
d7=(T>=0)&(T<86400); t7,la7,lo7=T[d7],LA[d7],LO[d7]
k=np.nonzero((la7[:-1]<0)&(la7[1:]>=0))[0][0]; tn=t7[k]
udot=2*np.pi/(101.9*60); inc=np.radians(98.9)
x=[np.radians(lo7[k])+TH0+WE*tn-omdot(udot,inc)*tn,-udot*tn,udot*1e3,inc]
def resid(x,T=T,u=u):
    r,v=analytic((x[0],x[1],x[2]*1e-3,x[3]),T); a,c,_=along_cross(r,v,u); return np.r_[a,c]
x=least_squares(lambda x: resid(x,T[d7],u[d7]),x,x_scale=[1e-4,1e-4,1e-7,1e-4]).x
x=least_squares(resid,x,x_scale=[1e-4,1e-4,1e-7,1e-4]).x
rf=resid(x).reshape(2,-1)
tv,lav,lov=load(glob.glob(f'{A}/*D20140310*')); a,c=resid(x,tv,unit(lav,lov)).reshape(2,-1)
p=[float(x[0]),float(x[1]),float(x[2]*1e-3),float(x[3])]
t0=((np.pi-p[1])%(2*np.pi))/p[2]; rn,_=analytic(p,np.array([t0])); _,lon=latlon(rn)
res=dict(source='CSU SSM/I FCDR V02R00 F15 spacecraft sub-points',params=p,period_min=2*np.pi/p[2]/60,inc_deg=float(np.degrees(p[3])),
         fit_rms_along_km=float(np.sqrt(np.mean(rf[0]**2))),fit_rms_cross_km=float(np.sqrt(np.mean(rf[1]**2))),
         validation_10Mar=dict(along_rms_km=float(np.sqrt(np.mean(a**2))),along_max_km=float(np.abs(a).max()),cross_rms_km=float(np.sqrt(np.mean(c**2)))),
         LTDN_h=float((t0/3600+lon[0]/15)%24))
J=json.load(open('/home/user/370/experiments/E18_observation_gap/orbits_dmsp_fit.json')); J['f15']=res
json.dump(J,open('/home/user/370/experiments/E18_observation_gap/orbits_dmsp_fit.json','w'),indent=1); print(json.dumps(res,indent=1))
