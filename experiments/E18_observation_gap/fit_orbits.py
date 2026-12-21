"""Fit analytic orbits to IMERG swath cells (fit on 7 Mar [+1 Mar], validate on held-out 14 Mar) and to DMSP SSJ ephemeris."""
import numpy as np, json, sys, glob, cdflib
sys.path.insert(0,'/home/user/370/experiments/E18_observation_gap')
from orbits import *
R=np.load('/home/user/370/data/cache/imerg/e18_cells.npy')
D=86400.0
P=lambda minutes: 2*np.pi/(minutes*60)
out={}
def stats(a,udot):
    dt_s=a/(R_E*udot)  # along-track km -> seconds
    return dict(n=int(len(a)),along_med_km=float(np.median(a)),along_iqr_km=[float(x) for x in np.percentile(a,[25,75])],dt_med_s=float(np.median(dt_s)))
def do(name,code,minutes,inc_deg,H,offset,claimed=None,days_fit=((0,D),(-6*D,-5*D)),cands=None):
    r=R[R[:,0]==code]
    if claimed is not None: r=r[~claimed]
    best=None
    for (mn,ic) in (cands or [(minutes,inc_deg)]):
        d7=(r[:,3]>=0)&(r[:,3]<D)
        sc,(O,u0)=hough(r[d7,3],r[d7,1],r[d7,2],P(mn),np.radians(ic),H,Rc=float(offset))
        if best is None or sc>best[0]: best=(sc,O,u0,mn,ic)
    sc,O,u0,mn,ic=best
    p=(O,u0,P(mn),np.radians(ic))
    # stage 2: day 7 only
    d7=(r[:,3]>=0)&(r[:,3]<D)
    p,off,m,a=refine(p,r[d7,3],r[d7,1],r[d7,2],H,offset=offset)
    # stage 3: day 7 + day 1
    f=np.zeros(len(r),bool)
    for a0,a1 in days_fit: f|=(r[:,3]>=a0)&(r[:,3]<a1)
    p,off,m,a=refine(p,r[f,3],r[f,1],r[f,2],H,offset=offset,sel=500)
    fitstat=stats(a,p[2])
    # validation: day 14 (held out)
    v=(r[:,3]>=7*D)&(r[:,3]<8*D)
    rr,vv=analytic(p,r[v,3]); av,cv,cd=along_cross(rr,vv,unit(r[v,1],r[v,2])); av=av-np.sqrt(np.maximum(off**2-cv**2,0)) if off else av
    mv=(np.abs(av)<600)&(np.abs(cv)<H+150)&(cd>0)
    valstat=stats(av[mv],p[2]); valstat['frac_cells_explained']=float(mv.mean())
    # final: all days
    p2,off2,m2,a2=refine(p,r[:,3],r[:,1],r[:,2],H,offset=offset,sel=500)
    # which cells of this code does the final orbit claim (for multi-satellite MHS)
    rr,vv=analytic(p2,r[:,3]); aa,cc,cd=along_cross(rr,vv,unit(r[:,1],r[:,2])); cl=(np.abs(aa-(np.sqrt(np.maximum(off2**2-cc**2,0)) if off2 else 0))<450)&(np.abs(cc)<H+200)&(cd>0)
    # local time of descending node (approx): sub-satellite at u=pi (descending equator crossing)
    t0=((np.pi-p2[1])%(2*np.pi))/p2[2]; rn,_=analytic(p2,np.array([t0])); la,lo=latlon(rn)
    ltdn=(t0/3600+lo[0]/15)%24
    res=dict(name=name,code=code,hough_score=int(sc),period_min=float(2*np.pi/p2[2]/60),inc_deg=float(np.degrees(p2[3])),
             params=[float(x) for x in p2],along_offset_km=float(off2),fit_day1_day7=fitstat,validation_day14=valstat,
             LTDN_h=float(ltdn),cells_claimed=int(cl.sum()))
    print(json.dumps(res),flush=True); out[name]=res
    json.dump(out,open('/home/user/370/experiments/E18_observation_gap/orbits_imerg_fit.json','w'),indent=1)
    if claimed is not None:
        idx=np.nonzero(~claimed)[0]; claimed[idx[cl]]=True
    return res
import json as _j
out.update(_j.load(open('/home/user/370/experiments/E18_observation_gap/orbits_imerg_fit.json')) if __import__('os').path.exists('/home/user/370/experiments/E18_observation_gap/orbits_imerg_fit.json') else {})
if 'SNPP' not in out: do('SNPP',11,101.44,98.74,1250,False)
do('GCOM-W1',3,98.83,98.19,725,780.0)
do('TRMM',1,92.56,34.96,440,485.0)
cl=np.zeros((R[:,0]==7).sum(),bool)
cands=[(102.12,99.1),(101.36,98.70)]
for k in range(4): do(f'MHS_{k}',7,None,None,1080,False,claimed=cl,cands=cands)
json.dump(out,open('/home/user/370/experiments/E18_observation_gap/orbits_imerg_fit.json','w'),indent=1)
