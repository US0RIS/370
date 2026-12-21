"""Null distributions of the primary class-1 metrics with MH370 marked."""
import numpy as np, json
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
CA='/home/user/370/data/cache/e18'; HERE='/home/user/370/experiments/E18_observation_gap'
P=json.load(open(f'{HERE}/percentiles.json')); mh=P['mh370_T_post_100']
R=np.load(f'{CA}/N1.npy'); N2=np.load(f'{CA}/N2.npy',allow_pickle=True).item(); N3=np.load(f'{CA}/N3.npy',allow_pickle=True).item()
sets=[('N1 time shift (1-14 Mar, 30 min)',R[:,1],R[:,2]),('N1 night-only',R[R[:,10]>0.5,1],R[R[:,10]>0.5,2]),
      ('N2 Indian Ocean (same UTC)',N2['IndianOcean']['F'],N2['IndianOcean']['G']),('N2b Indian Ocean (same local time)',N2['IndianOcean']['Fb'],N2['IndianOcean']['Gb']),
      ('N2 South Pacific',N2['SouthPacific']['F'],N2['SouthPacific']['G']),('N2 South Atlantic',N2['SouthAtlantic']['F'],N2['SouthAtlantic']['G']),
      ('N3 real routes x departures',N3['F'].ravel(),N3['G'].ravel())]
fig,ax=plt.subplots(2,len(sets),figsize=(3.1*len(sets),6),sharey='row')
for j,(nm,F,G) in enumerate(sets):
    ax[0,j].hist(F,bins=np.linspace(0,0.7,36),color='0.55'); ax[0,j].axvline(mh['F10'],color='r'); ax[0,j].set_title(nm,fontsize=8)
    ax[0,j].text(0.98,0.95,'p=%.2f'%np.mean(F<=mh['F10']),transform=ax[0,j].transAxes,ha='right',va='top',fontsize=8,color='r')
    ax[1,j].hist(G,bins=np.linspace(0,360,37),color='0.55'); ax[1,j].axvline(mh['Gmax'],color='r')
    ax[1,j].text(0.98,0.95,'p=%.2f'%np.mean(G>=mh['Gmax']),transform=ax[1,j].transAxes,ha='right',va='top',fontsize=8,color='r')
    ax[0,j].set_xlabel('F10 (fraction of minutes within 10 min of a scan)',fontsize=7); ax[1,j].set_xlabel('Gmax (min, longest unscanned interval)',fontsize=7)
ax[0,0].set_ylabel('count'); ax[1,0].set_ylabel('count')
fig.suptitle('Class-1 imager coverage: MH370 posterior (red line) vs null distributions. F10: p=P(null<=MH370); Gmax: p=P(null>=MH370)',fontsize=10)
plt.tight_layout(); plt.savefig(f'{HERE}/fig_nulls.png',dpi=100)
# N1 by start hour
prof=P['N1']['by_start_hour_UTC']; h=np.array([float(k) for k in prof]); g=np.array([v['Gmax_med'] for v in prof.values()]); gm=np.array([v['Gmax_max'] for v in prof.values()])
f=np.array([v['F10_med'] for v in prof.values()]); s=R[:,0]; hod=(s%86400)/3600
fig,ax=plt.subplots(1,2,figsize=(12,4))
ax[0].scatter(hod,R[:,2],s=5,c='0.6',label='each day'); ax[0].plot(h,g,'k-',label='median over 14 days'); ax[0].axvline(18.37,color='r',ls='--'); ax[0].plot([18.37],[mh['Gmax']],'r*',ms=12,label='MH370')
ax[0].set_xlabel('start time UTC (route geometry fixed)'); ax[0].set_ylabel('Gmax (min)'); ax[0].legend(fontsize=8)
ax[1].scatter(hod,R[:,1],s=5,c='0.6'); ax[1].plot(h,f,'k-'); ax[1].plot([18.37],[mh['F10']],'r*',ms=12); ax[1].set_xlabel('start time UTC'); ax[1].set_ylabel('F10')
plt.tight_layout(); plt.savefig(f'{HERE}/fig_timeshift.png',dpi=100)
N2=np.load(f'{CA}/N2.npy',allow_pickle=True).item()
print('IO frac tracks with 100% GEO VZA<=60:',float(np.mean(N2['IndianOcean']['g60']>=0.999)),'SP',float(np.mean(N2['SouthPacific']['g60']>=0.999)),'SA',float(np.mean(N2['SouthAtlantic']['g60']>=0.999)))
