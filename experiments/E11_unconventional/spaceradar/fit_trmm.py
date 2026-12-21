import numpy as np, sys
sys.path.insert(0,'/home/user/370/experiments/E11_unconventional/spaceradar')
from passes import passes, centreline
from orbitfit import fit, make, subpoint
# template: TRMM 3LE epoch 2013-10-08 (AleksanderLidtke/ConjunctionDetection, Covariance 3LEs/25063.txt)
tmpl=dict(inc=34.9592,ecc=0.0000368,argp=254.9765,bstar=0.26352e-3)
LEAD=61.0  # s: TMI scan-centre ground point is ~420 km ahead of the sub-satellite point (49 deg off-nadir, 402 km)
pts=[]
for p in passes(1):
    cl=centreline(p,0.5)
    ok=(np.abs(cl[:,0])<32)&np.isfinite(cl[:,3])
    w=cl[ok,2]; med=np.median(w)
    ok2=ok.copy(); ok2[ok]=np.abs(w-med)<0.15*med
    pts.append(cl[ok2])
P=np.vstack(pts); t=P[:,3]+LEAD
x,rms,sol=fit(tmpl,t,P[:,0],P[:,1],15.5620)
print('fit RAAN %.3f MA %.3f n %.5f rev/d  rms %.1f km  npts %d'%(x[0],x[1],x[2],rms,len(t)))
np.save('/home/user/370/experiments/E11_unconventional/spaceradar/trmm_fit.npy',np.r_[x,rms])
s=make(tmpl,*x)
tt=np.arange(17*3600,25*3600,60.0); la,lo,h,_=subpoint(s,tt)
print('mean altitude %.1f km'%h.mean())
for ti,a,b in zip(tt[::5],la[::5],lo[::5]):
    if 40<b<135: print('%5.2f h  %6.2f %7.2f'%(ti/3600,a,b))
r=sol.fun.reshape(2,-1)*111.2; d=np.hypot(r[0],r[1])
print('residual km: median %.1f  p90 %.1f max %.1f'%(np.median(d),np.percentile(d,90),d.max()))
# along/cross-track decomposition via time shift: find dt minimising distance per point
from orbitfit import gcdist
dts=np.arange(-120,121,2.0); best=[]
for ti,a,b in zip(t,P[:,0],P[:,1]):
    la2,lo2,_,_=subpoint(s,ti+dts); dd=gcdist(a,b,la2,lo2); k=np.argmin(dd); best.append((dts[k],dd[k]))
best=np.array(best); print('cross-track |d| median %.1f p90 %.1f km; along-track dt median %.1f s, IQR %.1f..%.1f s'%(np.median(best[:,1]),np.percentile(best[:,1],90),np.median(best[:,0]),*np.percentile(best[:,0],[25,75])))
