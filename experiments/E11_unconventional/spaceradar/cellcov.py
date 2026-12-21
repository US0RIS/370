"""Model-free coincidence: was the MH370 envelope point inside an IMERG-recorded PMW footprint cell within +-WIN s
of the satellite observation? Codes: 1 TMI(TRMM) 3 AMSR2(GCOM-W1, A-Train) 5 SSMIS(DMSP F16/17/18; OLS co-mounted)
7 MHS(NOAA-18/19, MetOp-A/B; AVHRR co-mounted) 11 ATMS(SNPP; VIIRS co-mounted) 20 SAPHIR(Megha-Tropiques).
Caveat: IMERG keeps ONE sensor per cell per half hour, so lower-priority sensors are under-counted."""
import numpy as np, json, sys
sys.path.insert(0,'.')
import envelope as E
R=np.load('/home/user/370/data/cache/imerg/imerg_cells_20140307.npy')
LAT0,LON0=-45.0,50.0
codes=[1,3,5,7,11,20]; names={1:'TMI/TRMM',3:'AMSR2/GCOM-W1',5:'SSMIS/DMSP',7:'MHS/NOAA-MetOp',11:'ATMS/SNPP',20:'SAPHIR/MT'}
starts=np.unique(R[:,4])
maps={}
for c in codes:
    for s in starts:
        r=R[(R[:,0]==c)&(R[:,4]==s)]
        m=np.full((701,801),np.nan,np.float32)
        i=np.round((r[:,1]-LAT0-0.05)/0.1).astype(int); j=np.round((r[:,2]-LON0-0.05)/0.1).astype(int)
        m[i,j]=r[:,3]; maps[(c,s)]=m
def check(t,la,lo,win):
    i=np.round((np.asarray(la)-LAT0-0.05)/0.1).astype(int); j=np.round((np.asarray(lo)-LON0-0.05)/0.1).astype(int)
    ok=(i>=0)&(i<=700)&(j>=0)&(j<=800); i=np.clip(i,0,700); j=np.clip(j,0,800)
    hit={}
    for c in codes:
        h=np.zeros(np.shape(la),bool)
        for s in starts:
            if s+1800<t-win or s>t+win: continue
            v=maps[(c,s)][i,j]; h|=ok&np.isfinite(v)&(np.abs(v-t)<=win)
        hit[c]=h
    return hit
WIN=float(sys.argv[1]) if len(sys.argv)>1 else 180.0
out={'win_s':WIN}
T,LA,LO,WT=E.env_A()
massA={c:0.0 for c in codes}; whenA={c:[] for c in codes}
for tg,la,lo,wt in zip(T,LA,LO,WT):
    anyhit={c:np.zeros(la.shape[1],bool) for c in codes}
    for k,t in enumerate(tg):
        h=check(t,la[k],lo[k],WIN)
        for c in codes:
            anyhit[c]|=h[c]
            if h[c].any(): whenA[c].append(round(t/3600,3))
    for c in codes: massA[c]+=wt[anyhit[c]].sum()
out['A_posterior_mass_observed']={names[c]:round(float(massA[c]),4) for c in codes}
out['A_times_h']={names[c]:(min(whenA[c]),max(whenA[c])) if whenA[c] else None for c in codes}
whenB={c:[] for c in codes}
for kind,tt,la,lo,wt in E.env_B():
    for k,t in enumerate(tt):
        h=check(t,la[k],lo[k],WIN)
        for c in codes:
            if h[c].any(): whenB[c].append((kind,round(t/3600,3),round(float(wt[h[c]].sum()/wt.sum()),3)))
out['B_hits']={names[c]:(whenB[c][:3]+whenB[c][-3:]) for c in codes}
ct,cp=E.env_C(step=60.0)
whenC={c:[] for c in codes}
for t,p in zip(ct,cp):
    if len(p)==0: continue
    h=check(t,p[:,0],p[:,1],WIN)
    for c in codes:
        if h[c].any():
            q=p[h[c]]; whenC[c].append((round(t/3600,3),round(float(q[:,0].min()),2),round(float(q[:,0].max()),2),round(float(q[:,1].mean()),2)))
out['C_hits_(t_h,latmin,latmax,meanlon)']={names[c]:whenC[c] for c in codes}
print(json.dumps(out,indent=1)); json.dump(out,open(f'cellcov_win{int(WIN)}.json','w'),indent=1)
