"""Extract IMERG V06 HQprecipSource/HQobservationTime cells (global, 0.5-deg subsample) for the PMW sensors used to
fit orbits: 1 TMI (TRMM), 3 AMSR2 (GCOM-W1), 7 MHS (NOAA-18/19, MetOp-A/B), 11 ATMS (SNPP).
Output: data/cache/imerg/e18_cells.npy rows (code, lat, lon, t[s since 2014-03-07 00:00 UTC])."""
import numpy as np, numcodecs, datetime as dt, os
C='/home/user/370/data/cache/imerg'; b=numcodecs.Blosc()
dec=lambda f,dtp,sh=None: (lambda a: a.reshape(sh) if sh else a)(np.frombuffer(b.decode(open(f,'rb').read()),dtp))
lat=dec(f'{C}/lat0','<f4'); lon=dec(f'{C}/lon0','<f4'); tt=dec(f'{C}/time_5','<i8'); base=5*44170
T0=dt.datetime(2014,3,7)
CH=list(range(30126,30132))+list(range(30162,30170))+list(range(30204,30210))
SUB=5
rows=[]
for c in CH:
    S=dec(f'{C}/HQprecipSource_{c}','<i2',(8,1800,3600))[:,::SUB,::SUB]; M=dec(f'{C}/HQobservationTime_{c}','<i2',(8,1800,3600))[:,::SUB,::SUB]
    la=lat[::SUB]; lo=lon[::SUB]
    for k in range(8):
        centre=dt.datetime(2000,6,1,0,15)+dt.timedelta(minutes=int(tt[c*8+k-base])); start=centre-dt.timedelta(minutes=15)
        s=S[k]; m=M[k]
        for code in (1,3,7,11):
            ii,jj=np.nonzero(s==code)
            ts=(start-T0).total_seconds()+60.0*m[ii,jj]+30.0
            rows.append(np.c_[np.full(ii.size,code),la[ii],lo[jj],ts])
R=np.vstack(rows).astype(np.float64)
np.save(f'{C}/e18_cells.npy',R)
for code in (1,3,7,11): r=R[R[:,0]==code]; print(code,len(r),r[:,3].min()/86400,r[:,3].max()/86400)
