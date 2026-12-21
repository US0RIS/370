import sys; sys.path.insert(0,'src')
import numpy as np, xarray as xr, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from contrail import contrail_flags
T=xr.concat([xr.open_dataset(f'data/cache/era5_t_{d}.nc')['t'] for d in ('20140307','20140308')],'time')
R=xr.concat([xr.open_dataset(f'data/cache/era5_r_{d}.nc')['r'] for d in ('20140307','20140308')],'time')
levs=[200,225,250,300]
out={}
fig,axs=plt.subplots(2,4,figsize=(20,9))
for k,(lev) in enumerate(levs):
  for j,hr in enumerate(['2014-03-07T19:00','2014-03-07T22:00']):
    t=T.sel(level=lev,time=hr).values; r=R.sel(level=lev,time=hr).values
    f,p,rhi=contrail_flags(t,r,lev*100.)
    ax=axs[j,k]; ax.pcolormesh(T.longitude,T.latitude,f.astype(int)+p.astype(int),vmin=0,vmax=2,cmap='Blues',shading='auto')
    ax.set_title(f'{lev} hPa {hr[11:16]}Z  (0 none,1 short-lived,2 persistent)')
plt.tight_layout(); plt.savefig('figures/E03_contrail_maps.png',dpi=80)
# summary by latitude band at FL350 (~240 hPa -> use 250/225) for each hour
rows=[]
for hr in T.time.values:
  for lev in levs:
    t=T.sel(level=lev,time=hr).values; r=R.sel(level=lev,time=hr).values
    f,p,rhi=contrail_flags(t,r,lev*100.)
    lat=T.latitude.values; lon=T.longitude.values
    sel=(lon>=85)&(lon<=105)
    for lo,hi in [(5,25),(-5,5),(-20,-5),(-30,-20),(-40,-30),(-45,-40)]:
      m=(lat>=lo)&(lat<hi)
      rows.append((str(hr)[:16],lev,lo,hi,f[np.ix_(m,sel)].mean(),p[np.ix_(m,sel)].mean()))
import csv
w=csv.writer(open('experiments/E03_contrail_climatology/band_fractions.csv','w'));w.writerow(['time','hPa','lat_lo','lat_hi','frac_forms','frac_persistent']);w.writerows(rows)
# Ulich & Bodin candidate pixel 5.3686N 94.1292E at 18:55:37 -> use 19 UTC
for lev in levs:
  t=float(T.sel(level=lev,time='2014-03-07T19:00').interp(latitude=5.3686,longitude=94.1292)); r=float(R.sel(level=lev,time='2014-03-07T19:00').interp(latitude=5.3686,longitude=94.1292))
  f,p,rhi=contrail_flags(np.array(t),np.array(r),lev*100.)
  print('pixel',lev,'T=%.1fK RH=%.0f%% forms=%s persistent=%s RHi=%.0f'%(t,r,bool(f),bool(p),rhi))
