"""Percentiles of MH370's values within each null (FREEZE definitions) and the forced-vs-chance decomposition."""
import numpy as np, json, sys
sys.path.insert(0,'/home/user/370/experiments/E18_observation_gap')
import engine as E, trajectories as TR
from run_nulls import summarize
HERE='/home/user/370/experiments/E18_observation_gap'; CA='/home/user/370/data/cache/e18'
M=json.load(open(f'{HERE}/mh370_values.json'))
# MH370 with the exact N1 subsample (100 draws, seed 1), for like-for-like comparison
tg,LA,LO,W=TR.t_post(100,seed=1); ev,_=E.class1_events(tg,LA,LO)
mF,mG,mN=summarize(ev,TR.T_START,TR.T_END,W); mFL,mGL,mNL=summarize(ev,TR.T_START,TR.T_END,W,True)
mh=dict(F10=mF,Gmax=mG,N=mN,F10_L=mFL,Gmax_L=mGL)
mv=M['T_viirs']['1']; mhv=dict(F10=mv['F10'],Gmax=mv['Gmax_mean'],N=mv['N_mean'])
def pct(null,val,kind):
    null=np.asarray(null,float)
    if kind=='low': return float(np.mean(null<=val+1e-9))   # F10, N: P(null <= MH370)
    return float(np.mean(null>=val-1e-9))                    # Gmax: P(null >= MH370)
def block(F,G,N,ref,extra=None):
    d=dict(n=int(len(F)),p_F10=pct(F,ref['F10'],'low'),p_Gmax=pct(G,ref['Gmax'],'high'),p_N=pct(N,ref['N'],'low'),
           null_F10_median=float(np.median(F)),null_F10_5_95=[float(x) for x in np.percentile(F,[5,95])],
           null_Gmax_median=float(np.median(G)),null_Gmax_5_95=[float(x) for x in np.percentile(G,[5,95])],null_N_median=float(np.median(N)))
    if extra: d.update(extra)
    return d
res=dict(mh370_T_post_100=mh,mh370_T_viirs=mhv)
# ---- N1 ----
R=np.load(f'{CA}/N1.npy'); s=R[:,0]; hod=((s%86400)/3600)
n1={}
n1['all_shifts']=block(R[:,1],R[:,2],R[:,3],mh)
n1['all_shifts_viirs_route']=block(R[:,7],R[:,8],R[:,9],mhv)
night=R[:,10]>0.5
n1['night_only']=block(R[night,1],R[night,2],R[night,3],mh)
same=(np.abs(hod-18.37)<0.5)   # 18:00 and 18:30 starts, all 14 days
n1['same_time_of_day_other_days']=block(R[same,1],R[same,2],R[same,3],mh,dict(values=[[float(x) for x in r] for r in R[same][:,[0,1,2,3]]]))
n1['class1L_all']=dict(p_F10=pct(R[:,4],mh['F10_L'],'low'),p_Gmax=pct(R[:,5],mh['Gmax_L'],'high'),null_F10_median=float(np.median(R[:,4])),null_Gmax_median=float(np.median(R[:,5])))
n1['class1L_night_only']=dict(p_F10=pct(R[night,4],mh['F10_L'],'low'),p_Gmax=pct(R[night,5],mh['Gmax_L'],'high'),null_F10_median=float(np.median(R[night,4])),null_Gmax_median=float(np.median(R[night,5])))
# time-of-day profile (median over days)
prof={}
for h in np.arange(0,24,0.5):
    m=np.abs(hod-h)<0.01
    prof['%05.2f'%h]=dict(F10_med=float(np.median(R[m,1])),F10_min=float(R[m,1].min()),F10_max=float(R[m,1].max()),Gmax_med=float(np.median(R[m,2])),Gmax_max=float(R[m,2].max()))
n1['by_start_hour_UTC']=prof
# 7 Mar +-1h, +-3h
d7=(s>=0)&(s<86400)
sh={}
for dh in (-3,-1,0,1,3):
    t=TR.T_START+dh*3600; k=np.argmin(np.abs(s-t)); sh['%+dh'%dh]=dict(start_utc=float(s[k]/3600),F10=float(R[k,1]),Gmax=float(R[k,2]),N=float(R[k,3]))
n1['7Mar_departure_shifts']=sh
# day-to-day at the same start time (nearest 18:30 grid)
dd={}
for day in range(-6,8):
    t=day*86400+18.5*3600; k=np.argmin(np.abs(s-t)); dd[f'{day+7:02d} Mar 18:30']=dict(F10=float(R[k,1]),Gmax=float(R[k,2]),N=float(R[k,3]))
n1['same_start_each_day_18:30']=dd
res['N1']=n1
# ---- N2 ----
N2=np.load(f'{CA}/N2.npy',allow_pickle=True).item(); n2={}
for b,v in N2.items():
    n2[b]=block(v['F'],v['G'],v['N'],mh)
    n2[b+'_N2b_same_local_time']=block(v['Fb'],v['Gb'],v['Nb'],mh)
    n2[b+'_class1L']=dict(p_F10=pct(v['FL'],mh['F10_L'],'low'),p_Gmax=pct(v['GL'],mh['Gmax_L'],'high'),null_F10_median=float(np.median(v['FL'])))
    rem=v['mindist_land']>500
    n2[b+'_remote_gt500km']=block(v['F'][rem],v['G'][rem],v['N'][rem],mh)
    n2[b+'_class2_vza60']=dict(p=pct(v['g60'],M['T_post']['2']['frac_vza60'],'low'),null_median=float(np.median(v['g60'])),null_mean=float(np.mean(v['g60'])))
    n2[b+'_class3_land250']=dict(p=pct(v['l250'],M['T_post']['3']['frac_any_land_250NM'],'low'),null_median=float(np.median(v['l250'])),null_frac_zero=float(np.mean(v['l250']==0)))
    # within Indian Ocean: dependence on latitude of track midpoint
    if b=='IndianOcean':
        lb={}
        for a in range(-50,25,10):
            m=(v['latm']>=a)&(v['latm']<a+10)
            if m.sum()>20: lb[f'{a}..{a+10}']=dict(n=int(m.sum()),F10_med=float(np.median(v['F'][m])),Gmax_med=float(np.median(v['G'][m])))
        n2[b+'_by_mid_latitude']=lb
res['N2']=n2
# ---- N3 ----
N3=np.load(f'{CA}/N3.npy',allow_pickle=True).item()
F,G,N=N3['F'],N3['G'],N3['N']
res['N3']=dict(routes=N3['names'],dropped=N3['dropped'],all=block(F.ravel(),G.ravel(),N.ravel(),mh),
               per_route={nm:dict(F10_med=float(np.median(F[:,j])),Gmax_med=float(np.median(G[:,j])),p_F10=pct(F[:,j],mh['F10'],'low'),p_Gmax=pct(G[:,j],mh['Gmax'],'high')) for j,nm in enumerate(N3['names'])},
               class2_vza60={nm:float(N3['g60'][j]) for j,nm in enumerate(N3['names'])},class3_land250={nm:float(N3['l250'][j]) for j,nm in enumerate(N3['names'])})
json.dump(res,open(f'{HERE}/percentiles.json','w'),indent=1)
def show(k,d): print(f"{k:45s} n={d['n']:5d} pF10={d['p_F10']:.3f} pGmax={d['p_Gmax']:.3f} pN={d['p_N']:.3f} | null F10 med {d['null_F10_median']:.3f} Gmax med {d['null_Gmax_median']:.0f} [{d['null_Gmax_5_95'][0]:.0f},{d['null_Gmax_5_95'][1]:.0f}]")
print('MH370',mh,'VIIRS',mhv)
for k,d in n1.items():
    if 'p_N' in d: show('N1 '+k,d)
print('N1 1L',n1['class1L_all'],n1['class1L_night_only'])
for k,d in n2.items():
    if 'p_N' in d: show('N2 '+k,d)
    else: print('N2',k,d)
show('N3 all',res['N3']['all'])
print(json.dumps(sh)); print(json.dumps(dd))
