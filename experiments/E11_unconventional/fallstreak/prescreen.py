"""H188 pre-screen: was there a supercooled-liquid cloud layer, visible from above, at the MH370 end points at 00:19 UTC?
ERA5 (ARCO GCS) clwc, ciwc, T, cc at 00 and 01 UTC 8 Mar 2014, linearly interpolated to 00:19.
Criterion SLW: some pressure level 300-850 hPa with T in [-38,-5] C, clwc >= THR and cc >= 0.3.
Visible: total cloud fraction above that layer (max-overlap proxy: max cc over higher levels) < 0.5."""
import numpy as np, numcodecs, sys
sys.path.insert(0,'/home/user/370/experiments/E11_unconventional/spaceradar')
import envelope as E
C='/home/user/370/data/cache/era5_cloud'; b=numcodecs.Blosc()
lev=np.frombuffer(b.decode(open(f'{C}/level0','rb').read()),'<i8')
def load(v,h): return np.frombuffer(b.decode(open(f'{C}/{v}_{h}','rb').read()),'<f4').reshape(37,721,1440)
w=19.5/60
F={}
for v in ['specific_cloud_liquid_water_content','specific_cloud_ice_water_content','temperature','fraction_of_cloud_cover']:
    F[v]=(1-w)*load(v,1000896)+w*load(v,1000897)
lat=90-0.25*np.arange(721); lon=0.25*np.arange(1440)
T,LA,LO,WT=E.env_A()
ela=np.concatenate([la[-3] for la in LA]); elo=np.concatenate([lo[-3] for lo in LO]); ew=np.concatenate(WT)  # 00:19:29 row
i=np.round((90-ela)/0.25).astype(int); j=np.round(elo/0.25).astype(int)%1440
q=F['specific_cloud_liquid_water_content'][:,i,j]; tk=F['temperature'][:,i,j]-273.15; cc=F['fraction_of_cloud_cover'][:,i,j]
mid=(lev>=300)&(lev<=850)
res={}
for THR in [1e-6,1e-5,5e-5]:
    slw=mid[:,None]&(tk>=-38)&(tk<=-5)&(q>=THR)&(cc>=0.3)
    vis=np.zeros_like(slw)
    for k in range(37):
        above=np.max(cc[:k],axis=0) if k>0 else np.zeros(cc.shape[1])
        vis[k]=slw[k]&(above<0.5)
    res[THR]=(float(np.sum(ew*slw.any(0))/ew.sum()), float(np.sum(ew*vis.any(0))/ew.sum()))
    print('clwc>=%.0e: P(SLW layer at end point)=%.2f  P(SLW & visible from above)=%.2f'%(THR,*res[THR]))
# where: levels / temperatures of SLW
slw=mid[:,None]&(tk>=-38)&(tk<=-5)&(q>=1e-5)&(cc>=0.3)
kk,nn=np.nonzero(slw)
if len(kk): print('SLW levels (hPa) counts:',dict(zip(*np.unique(lev[kk],return_counts=True))), 'T range %.1f..%.1f'%(tk[kk,nn].min(),tk[kk,nn].max()))
# regional map summary along 7th arc band
box=(lat<=-25)&(lat>=-42); boxl=(lon>=80)&(lon<=100)
Q=F['specific_cloud_liquid_water_content'][:,box][:,:,boxl]; TT=F['temperature'][:,box][:,:,boxl]-273.15; CC=F['fraction_of_cloud_cover'][:,box][:,:,boxl]
s=(mid[:,None,None]&(TT>=-38)&(TT<=-5)&(Q>=1e-5)&(CC>=0.3)).any(0)
print('fraction of 25-42S 80-100E box with SLW layer: %.2f'%s.mean())
tcc=CC.max(0); print('box mean max-cc %.2f'%tcc.mean())
for la_ in range(-42,-24,2):
    r=(lat[box]<=la_+1)&(lat[box]>la_-1); print(' lat %d: SLW frac %.2f, any cloud(cc>.3) frac %.2f'%(la_, s[r].mean(), (tcc[r]>0.3).mean()))
print('\nEnd-point column means (posterior-weighted): level hPa, T C, cc, clwc g/kg, ciwc g/kg')
qi=F['specific_cloud_ice_water_content'][:,i,j]
for k in range(37):
    if lev[k]<200: continue
    print('%5d %7.1f %5.2f %7.4f %7.4f'%(lev[k],np.sum(ew*tk[k])/ew.sum(),np.sum(ew*cc[k])/ew.sum(),1e3*np.sum(ew*q[k])/ew.sum(),1e3*np.sum(ew*qi[k])/ew.sum()))
# relaxed: any liquid at T<0 with cc>=0.1, any level
s2=(tk<=0)&(q>=1e-6)&(cc>=0.1); print('relaxed (T<=0, clwc>=1e-6, cc>=0.1, any level): P=%.3f'%(np.sum(ew*s2.any(0))/ew.sum()))
