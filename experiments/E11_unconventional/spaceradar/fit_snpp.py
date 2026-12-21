"""SNPP orbit from IMERG ATMS (code 11) cells; positive control: the Ulich-Bodin VIIRS-DNB pixel time/location."""
import sys, numpy as np
sys.path.insert(0,'/home/user/370/experiments/E11_unconventional/spaceradar')
from passes import passes, centreline
from orbitfit import fit, make, subpoint, gcdist
tmpl=dict(inc=98.74,ecc=0.00012,argp=90.0,bstar=1e-4)   # generic SNPP shape (sun-synchronous, 824 km)
pts=[]
for p in passes(11):
    cl=centreline(p,0.5); ok=np.isfinite(cl[:,3])&(cl[:,2]>1500)&(cl[:,2]<3200)
    pts.append(cl[ok]); print('pass %.2f-%.2f h n=%d centre pts %d'%(p[:,3].min()/3600,p[:,3].max()/3600,len(p),ok.sum()))
P=np.vstack(pts)
x,rms,sol=fit(tmpl,P[:,3],P[:,0],P[:,1],14.195)
print('fit',x,'rms km',rms)
s=make(tmpl,*x)
dts=np.arange(-60,61,1.0); best=[]
for ti,a,b in zip(P[:,3],P[:,0],P[:,1]):
    la2,lo2,_,_=subpoint(s,ti+dts); dd=gcdist(a,b,la2,lo2); k=np.argmin(dd); best.append((dts[k],dd[k]))
best=np.array(best); print('cross-track median %.1f km p90 %.1f; dt median %.1f s'%(np.median(best[:,1]),np.percentile(best[:,1],90),np.median(best[:,0])))
np.save('/home/user/370/experiments/E11_unconventional/spaceradar/snpp_fit.npy',np.r_[x,rms])
# positive control
tp=18*3600+55*60+37; la,lo,h,_=subpoint(s,np.arange(tp-600,tp+600,1.0))
d=gcdist(5.3686,94.1292,la,lo); k=np.argmin(d)
print('Pixel: SNPP closest approach at %.0f s from 18:55:37, nadir distance %.0f km (VIIRS half-swath 1520 km), alt %.0f km'%(k-600,d[k],h[k]))
la0,lo0,_,_=subpoint(s,np.array([tp])); print('sub-satellite point at 18:55:37: %.2f %.2f, distance %.0f km'%(la0[0],lo0[0],gcdist(5.3686,94.1292,la0,lo0)[0]))
