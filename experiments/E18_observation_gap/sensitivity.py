"""Sensitivity (not pre-registered): usable half-swath = 0.8 x nominal (edge pixels degraded); N1 two-way variance decomposition."""
import numpy as np, json, sys
sys.path.insert(0,'/home/user/370/experiments/E18_observation_gap')
import constellation as C, engine as E, trajectories as TR, run_nulls as RN
HERE='/home/user/370/experiments/E18_observation_gap'; CA='/home/user/370/data/cache/e18'
out={}
# ---- variance decomposition of N1 (nominal swaths) ----
R=np.load(f'{CA}/N1.npy'); s=R[:,0]; day=np.floor(s/86400).astype(int); hod=np.round((s%86400)/1800).astype(int)
for col,nm in ((2,'Gmax'),(1,'F10')):
    y=R[:,col]; A=np.zeros((14,48))
    for d,h,v in zip(day-day.min(),hod,y): A[d,h]=v
    g=A.mean(); hr=A.mean(0)-g; dy=A.mean(1)-g; tot=((A-g)**2).sum()
    out[f'N1_variance_share_{nm}']=dict(time_of_day=float(48*0+14*(hr**2).sum()/tot),day=float(48*(dy**2).sum()/tot),
        interaction_residual=float(((A-g-hr[None]-dy[:,None])**2).sum()/tot),
        time_of_day_profile_range=[float(hr.min()+g),float(hr.max()+g)],sd_over_days_at_fixed_hour_median=float(np.median(A.std(0))))
# ---- MH370 contribution of each platform (leave-one-out) ----
tg,LA,LO,W=TR.t_post(100,seed=1)
base=dict(C.PLATFORMS); loo={}
ev,pl=E.class1_events(tg,LA,LO)
for k,p in enumerate(pl):
    ev2=[e[e[:,1]!=k] for e in ev]; F,G,N=RN.summarize(ev2,TR.T_START,TR.T_END,W); loo[p]=dict(F10=F,Gmax=G,N=N)
out['MH370_leave_one_platform_out']=loo
# ---- shrunken swaths ----
for p,v in base.items(): C.PLATFORMS[p]=(v[0],0.8*v[1],v[2],v[3])
ev,_=E.class1_events(tg,LA,LO); mF,mG,mN=RN.summarize(ev,TR.T_START,TR.T_END,W)
starts=np.arange(-6*86400,8*86400,1800.0); rows=[]
for st in starts:
    d=st-TR.T_START; e,_=E.class1_events(tg+d,LA,LO); rows.append(RN.summarize(e,TR.T_START+d,TR.T_END+d,W))
rows=np.array(rows)
rng=np.random.default_rng(7); tgr,LAr,LOr=RN.random_tracks(RN.BASINS['IndianOcean'],1500,rng)
e,_=E.class1_events(tgr+TR.T_START,LAr,LOr); F2,G2,N2=RN.summarize(e,TR.T_START,TR.T_END)
out['swath_0p8']=dict(MH370=dict(F10=mF,Gmax=mG,N=mN),
    N1=dict(p_F10=float(np.mean(rows[:,0]<=mF)),p_Gmax=float(np.mean(rows[:,1]>=mG)),null_Gmax_median=float(np.median(rows[:,1]))),
    N2_IO=dict(p_F10=float(np.mean(F2<=mF)),p_Gmax=float(np.mean(G2>=mG)),null_Gmax_median=float(np.median(G2))))
json.dump(out,open(f'{HERE}/sensitivity.json','w'),indent=1); print(json.dumps(out,indent=1))
