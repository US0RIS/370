import sys, json, glob; sys.path.insert(0,'src')
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from satcom import *; from data_io import load_atsb_ephemeris
from flight import Wind, Declination, propagate, MODES
eph=load_atsb_ephemeris()
fig,ax=plt.subplots(figsize=(9,11))
hms=lambda h,m,s,d=0:d*86400+h*3600+m*60+s
# arcs
for t,b,lab in [(hms(19,41,3),11500,'19:41'),(hms(20,41,5),11740,'20:41'),(hms(21,41,27),12780,'21:41'),(hms(22,41,22),14540,'22:41'),(hms(0,11,0,1),18040,'00:11'),(hms(0,19,29,1),18400,'00:19 (7th)')]:
    la=np.arange(-45,15,0.25); lo=[]
    for l in la:
        L=np.linspace(75,115,8001); bb=bto_model(t,geodetic_to_ecef(np.full_like(L,l),L,10668.),eph,-495679.); lo.append(L[np.argmin(abs(bb-b))])
    ax.plot(lo,la,'k-',lw=0.6,alpha=0.5); ax.text(lo[-1],la[-1],lab,fontsize=7)
summary={}
for tag in ['','_no2314']:
    Z={m:json.load(open(f'experiments/E02_path_ensemble/out/{m}{tag}.json'))['log_evidence'] for m in MODES}
    zmax=max(Z.values()); w={m:np.exp(Z[m]-zmax) for m in MODES}; s=sum(w.values()); w={m:w[m]/s for m in MODES}
    ends=[]
    for m in MODES:
        d=np.load(f'experiments/E02_path_ensemble/out/{m}{tag}_samples.npz'); n=int(round(w[m]*3000))
        if n==0: continue
        k=np.random.default_rng(0).choice(len(d['X']),n)
        ends.append(np.c_[d['lat'][-2][k],d['lon'][-2][k]])
        if tag=='':
            for j in k[:40]: ax.plot(d['lon'][:,j],d['lat'][:,j],'-',lw=0.3,alpha=0.4,color={'LNAV':'C0','CTT':'C1','CTH':'C2','CMT':'C3','CMH':'C4'}[m])
    E_=np.vstack(ends)
    summary['with2314' if tag=='' else 'no2314']=dict(mode_weights={m:round(float(w[m]),4) for m in MODES},
        end_lat_pct={p:round(float(np.percentile(E_[:,0],p)),2) for p in (2.5,16,50,84,97.5)},
        end_lon_pct={p:round(float(np.percentile(E_[:,1],p)),2) for p in (2.5,16,50,84,97.5)},
        frac_north_of_33S=float(np.mean(E_[:,0]>-33)), frac_33_39S=float(np.mean((E_[:,0]<=-33)&(E_[:,0]>=-39.3))), frac_south_of_39_3S=float(np.mean(E_[:,0]<-39.3)))
    if tag=='': ax.scatter(E_[:,1],E_[:,0],s=2,c='r',alpha=0.3,label='00:19 end points (evidence-weighted, all modes)')
ax.plot(94.2083,5.3572,'m*',ms=14,label='Ulich & Bodin VIIRS pixel (parallax-corr.)')
ax.plot(96.5,6.5,'ks',label='last radar ~18:22 (MEKAR)')
ax.set_xlim(75,112); ax.set_ylim(-45,12); ax.set_aspect(1/np.cos(np.radians(17))); ax.grid(alpha=0.3); ax.legend(loc='lower left',fontsize=8)
ax.set_title('E02: BTO/BFO constant-mode path ensemble (19:41-00:19), ERA5 winds\nlines: sample paths by mode (C0 LNAV, C1 CTT, C2 CTH, C3 CMT, C4 CMH)')
plt.savefig('figures/E02_path_ensemble_map.png',dpi=110,bbox_inches='tight')
json.dump(summary,open('experiments/E02_path_ensemble/out/combined_summary.json','w'),indent=1); print(json.dumps(summary,indent=1))
