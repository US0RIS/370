"""Swath coincidence of fitted satellite orbits with the MH370 envelope (A, B, C)."""
import sys, numpy as np, json
sys.path.insert(0,'/home/user/370/experiments/E11_unconventional/spaceradar')
from orbitfit import make, subpoint, gcdist
import envelope as E
def sat_track(tmpl,x,t0=18*3600,t1=24.6*3600,dt=2.0):
    s=make(tmpl,*x[:3]); tt=np.arange(t0,t1,dt); la,lo,h,_=subpoint(s,tt); return tt,la,lo,h
def min_offset(track, t, la, lo, win=90.0):
    """for aircraft points (scalar time t, arrays la, lo) return min distance to sub-satellite point over t+-win"""
    tt,sla,slo,_=track; k=(tt>=t-win)&(tt<=t+win)
    if not k.any(): return np.full(np.shape(la),np.inf), None
    d=gcdist(np.asarray(la)[...,None],np.asarray(lo)[...,None],sla[k],slo[k])
    j=np.argmin(d,axis=-1); return d.min(axis=-1), tt[k][j]
def run(name,tmpl,x,half_swath,out):
    tr=sat_track(tmpl,x)
    res={'sensor':name,'half_swath_km':half_swath}
    # A
    T,LA,LO,WT=E.env_A()
    bestA=np.inf; pA=0.0; recA=None
    for tg,la,lo,wt in zip(T,LA,LO,WT):
        hit=np.zeros(la.shape[1],bool)
        for i,t in enumerate(tg):
            d,ts=min_offset(tr,t,la[i],lo[i])
            if d.min()<bestA: bestA=d.min(); recA=(t,float(la[i][np.argmin(d)]),float(lo[i][np.argmin(d)]))
            hit|=d<=half_swath
        pA+=wt[hit].sum()
    res['A_min_nadir_distance_km']=float(bestA); res['A_at']=recA; res['A_posterior_mass_in_swath']=float(pA)
    # B
    bestB=np.inf; recB=None
    for kind,tt,la,lo,wt in E.env_B():
        for i,t in enumerate(tt):
            d,ts=min_offset(tr,t,la[i],lo[i])
            if d.min()<bestB: bestB=d.min(); recB=(kind,t,float(la[i][np.argmin(d)]),float(lo[i][np.argmin(d)]))
    res['B_min_nadir_distance_km']=float(bestB); res['B_at']=recB
    # C
    ct,cp=E.env_C(step=120.0)
    bestC=np.inf; recC=None
    for t,p in zip(ct,cp):
        if len(p)==0: continue
        d,ts=min_offset(tr,t,p[:,0],p[:,1],win=60.0)
        if d.min()<bestC: bestC=d.min(); recC=(t,float(p[np.argmin(d),0]),float(p[np.argmin(d),1]))
    res['C_min_nadir_distance_km']=float(bestC); res['C_at']=recC
    print(json.dumps(res,indent=1)); out.append(res)
if __name__=='__main__':
    tmpl=dict(inc=34.9592,ecc=0.0000368,argp=254.9765,bstar=0.26352e-3)
    x=np.load('/home/user/370/experiments/E11_unconventional/spaceradar/trmm_fit.npy')
    out=[]
    run('TRMM PR (247 km swath)',tmpl,x,123.5,out)
    run('TRMM TMI (878 km swath)',tmpl,x,439.0,out)
    json.dump(out,open('/home/user/370/experiments/E11_unconventional/spaceradar/coverage_trmm.json','w'),indent=1)
