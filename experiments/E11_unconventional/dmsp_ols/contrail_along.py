"""Contrail formation (Schmidt-Appleman, eta 0.32) and persistence (RHi>=100%) along each E02 posterior path at the
sample's own flight level, ERA5 (cached NCAR subset), nearest hour, log-p interpolation.
Evaluated (a) at the DMSP pass (22:24 UTC), (b) over the last hour 23:14-00:19 UTC (sunrise geostationary window)."""
import sys, numpy as np, xarray as xr
sys.path.insert(0,'/home/user/370/src'); sys.path.insert(0,'/home/user/370/experiments/E11_unconventional/spaceradar')
from contrail import contrail_flags
from flight import fl_to_pressure
import envelope as E
R='/home/user/370/data/cache'
r=xr.concat([xr.open_dataset(f'{R}/era5_r_{d}.nc')['r'] for d in ('20140307','20140308')],'time')
t=xr.concat([xr.open_dataset(f'{R}/era5_t_{d}.nc')['t'] for d in ('20140307','20140308')],'time')
tsec=(r.time.values-np.datetime64('2014-03-07T00:00'))/np.timedelta64(1,'s')
lev=r.level.values; lat=r.latitude.values; lon=r.longitude.values
RV=r.values; TV=t.values
def at(ts,la,lo,p_pa):
    it=np.argmin(np.abs(tsec[:,None]-ts[None,:]),axis=0)
    i=np.clip(np.round((lat[0]-la)/0.25).astype(int),0,len(lat)-1); j=np.clip(np.round((lo-lon[0])/0.25).astype(int),0,len(lon)-1)
    lp=np.log(p_pa/100.0); L=np.log(lev)
    k=np.clip(np.searchsorted(L,lp)-1,0,len(lev)-2); w=(lp-L[k])/(L[k+1]-L[k])
    rr=(1-w)*RV[it,k,i,j]+w*RV[it,k+1,i,j]; tt=(1-w)*TV[it,k,i,j]+w*TV[it,k+1,i,j]
    return contrail_flags(tt,rr,p_pa)
T,LA,LO,WT=E.env_A()
modes=list(E.W.keys())
form_dmsp=0; pers_dmsp=0; form_last=0; pers_last=0; W=0
fl_all=[];w_all=[]
for m,tg,la,lo,wt in zip(modes,T,LA,LO,WT):
    X=np.load(f'/home/user/370/experiments/E02_path_ensemble/out/{m}_samples.npz')['X']; fl=X[:,3]; p=fl_to_pressure(fl)
    k=np.argmin(np.abs(tg-(22*3600+24*60)))
    f,pe,_=at(np.full(la.shape[1],tg[k]),la[k],lo[k],p); form_dmsp+=wt[f].sum(); pers_dmsp+=wt[pe].sum()
    sel=np.nonzero((tg>=23*3600+14*60)&(tg<=24*3600+19*60))[0]
    fa=np.zeros(la.shape[1]); pa=np.zeros(la.shape[1])
    for kk in sel:
        f,pe,_=at(np.full(la.shape[1],tg[kk]),la[kk],lo[kk],p); fa+=f; pa+=pe
    form_last+=np.sum(wt*fa/len(sel)); pers_last+=np.sum(wt*pa/len(sel)); W+=wt.sum()
    fl_all.append(fl); w_all.append(wt)
fl_all=np.concatenate(fl_all); w_all=np.concatenate(w_all)
print('posterior P(FL>=380) = %.2f'%(w_all[fl_all>=380].sum()/w_all.sum()))
print('At DMSP pass 22:24: P(contrail forms)=%.2f  P(persistent)=%.3f'%(form_dmsp/W,pers_dmsp/W))
print('Last hour 23:14-00:19: mean fraction of path with formation %.2f, with persistence %.3f'%(form_last/W,pers_last/W))
