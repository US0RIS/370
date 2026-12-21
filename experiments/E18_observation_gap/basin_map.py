"""Basin-wide map of hours unobserved by class-1 imagers, 7 Mar 18:00 - 8 Mar 01:30 UTC, and time-of-night x latitude panel."""
import numpy as np, json, sys
sys.path.insert(0,'/home/user/370/experiments/E18_observation_gap')
import constellation as C, trajectories as TR, geo_radar as G
from orbits import unit
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE='/home/user/370/experiments/E18_observation_gap'
t0,t1=18*3600.0,25.5*3600; tg=np.arange(t0,t1+1,20.0)
lat=np.arange(-59.75,30,0.5); lon=np.arange(20.25,150,0.5); LO,LA=np.meshgrid(lon,lat)
pts=np.c_[LA.ravel(),LO.ravel()]; U=unit(pts[:,0],pts[:,1])
ev=[[] for _ in range(len(pts))]
for p in C.PLATFORMS:
    for a in range(0,len(pts),2000):
        ni,te,cr=C.events(p,tg,U[a:a+2000])
        for i,t in zip(ni,te): ev[a+i].append(t)
gap=np.zeros(len(pts)); nev=np.zeros(len(pts),int)
tmin=np.arange(t0,t1+1,600.0); since=np.full((len(pts),len(tmin)),np.nan)
for i,e in enumerate(ev):
    e=np.sort(e); nev[i]=len(e); gap[i]=np.max(np.diff(np.r_[t0,e,t1]))/3600
    if len(e):
        k=np.searchsorted(e,tmin,side='right'); ok=k>0; since[i,ok]=(tmin[ok]-e[k[ok]-1])/60
gap=gap.reshape(LA.shape); nev=nev.reshape(LA.shape); since=since.reshape(LA.shape+(len(tmin),))
land=G.is_land(LA,LO)
np.savez_compressed('/home/user/370/data/cache/e18/basin_grid.npz',lat=lat,lon=lon,gap_h=gap,n_events=nev,since_min=since,tmin=tmin)
# summary stats over open ocean
oc=~land
def q(m): return dict(median=float(np.median(gap[m])),p10=float(np.percentile(gap[m],10)),p90=float(np.percentile(gap[m],90)),max=float(gap[m].max()))
corr=(LA<=10)&(LA>=-40)&(LO>=85)&(LO<=100)
summ=dict(window='2014-03-07 18:00 to 2014-03-08 01:30 UTC',ocean=q(oc),corridor_85_100E_40S_10N=q(oc&corr),
          ocean_no_event_frac=float((nev[oc]==0).mean()),
          ocean_by_lat_band={f'{a}..{a+10}':q(oc&(LA>=a)&(LA<a+10)) for a in range(-60,30,10)})
# GeoJSON at 1 deg (mean of 4 cells)
feats=[]
for i in range(0,len(lat),2):
    for j in range(0,len(lon),2):
        g=gap[i:i+2,j:j+2]; o=oc[i:i+2,j:j+2]
        if not o.any(): continue
        la0,lo0=lat[i]-0.25,lon[j]-0.25
        feats.append(dict(type='Feature',geometry=dict(type='Polygon',coordinates=[[[lo0,la0],[lo0+1,la0],[lo0+1,la0+1],[lo0,la0+1],[lo0,la0]]]),
                          properties=dict(longest_unobserved_h=round(float(g[o].mean()),2),n_class1_events=round(float(nev[i:i+2,j:j+2][o].mean()),1))))
json.dump(dict(type='FeatureCollection',properties=dict(description='Longest interval without a class-1 imager scan (hours), 2014-03-07 18:00-03-08 01:30 UTC; E18'),features=feats),open(f'{HERE}/basin_unobserved_1deg.geojson','w'))
# figure
tgp,LAp,LOp,W=TR.t_post(150,seed=3); tv,LV,LOV,WV=TR.t_viirs()
fig,ax=plt.subplots(1,2,figsize=(16,7),gridspec_kw=dict(width_ratios=[1.6,1]))
g2=np.where(land,np.nan,gap)
im=ax[0].pcolormesh(lon,lat,g2,cmap='viridis',vmin=0,vmax=4.5,shading='auto')
ax[0].contour(lon,lat,land.astype(float),[0.5],colors='k',linewidths=0.5)
ax[0].plot(LOp,LAp,color='w',alpha=0.05,lw=0.6); ax[0].plot(LOV,LV,color='r',lw=1.2,alpha=0.8)
ax[0].plot([],[],color='w',label='E02 posterior (T_post, 150 draws)'); ax[0].plot([],[],color='r',label='VIIRS-route family (E05)')
ax[0].legend(loc='lower left',fontsize=8,facecolor='0.7'); plt.colorbar(im,ax=ax[0],label='longest interval with no class-1 imager scan (h)')
ax[0].set_title('Hours unobserved by class-1 imagers, 7 Mar 18:00 - 8 Mar 01:30 UTC\n(VIIRS, MODIS, AVHRR, OLS, TRMM VIRS; thermal counts at night)')
ax[0].set_xlabel('lon'); ax[0].set_ylabel('lat')
band=(lon>=88)&(lon<=96); s=np.nanmean(np.where(land[:,band,None],np.nan,since[:,band,:]),axis=1)
im2=ax[1].pcolormesh(tmin/3600,lat,s/60,cmap='magma_r',vmin=0,vmax=6,shading='auto')
# MH370 posterior median latitude vs time
med=np.median(LAp,1); ax[1].plot(tgp/3600,med,'c-',lw=2,label='T_post median lat'); ax[1].fill_between(tgp/3600,np.percentile(LAp,5,1),np.percentile(LAp,95,1),color='c',alpha=0.2)
ax[1].plot(tv/3600,LV[:,0],'r--',lw=1,label='VIIRS route')
plt.colorbar(im2,ax=ax[1],label='time since last class-1 scan (h), mean over 88-96E (NaN=none since 18:00)')
ax[1].set_xlabel('UTC hour (7 Mar; >24 = 8 Mar)'); ax[1].set_ylabel('lat'); ax[1].legend(fontsize=8); ax[1].set_title('Time-of-night x latitude, corridor longitudes 88-96E')
plt.tight_layout(); plt.savefig(f'{HERE}/fig_basin_unobserved.png',dpi=110)
json.dump(summ,open(f'{HERE}/basin_summary.json','w'),indent=1); print(json.dumps(summ,indent=1))
