"""Trajectory sets (FREEZE): T_post (E02 posterior + 18:22 radar connector) and T_viirs (E05 route family).
Returns times (s since 2014-03-07 00:00 UTC) on a common grid and lat/lon arrays (T, N) with weights (N,)."""
import numpy as np, json
REPO='/home/user/370'
T_START=18*3600+22*60+12; T_END=24*3600+19*60+29
W={'LNAV':0.5641,'CTT':0.3883,'CTH':0.0475}
RADAR=(6.5,96.5); PIXEL=(18*3600+55*60+37,5.3686,94.1292)
def grid(step=20.0): return np.arange(T_START,T_END+0.1,step)
def t_post(n=600,step=20.0,seed=0):
    rng=np.random.default_rng(seed); tg=grid(step); LA=[];LO=[]
    modes=list(W); p=np.array([W[m] for m in modes]); p/=p.sum()
    pick=rng.choice(len(modes),n,p=p)
    for mi,m in enumerate(modes):
        k=(pick==mi).sum()
        if k==0: continue
        d=np.load(f'{REPO}/experiments/E02_path_ensemble/out/{m}_samples.npz'); t=d['times']
        js=rng.choice(d['lat'].shape[1],k,replace=False)
        for j in js:
            tt=np.r_[T_START,t]; la=np.r_[RADAR[0],d['lat'][:,j]]; lo=np.r_[RADAR[1],d['lon'][:,j]]
            LA.append(np.interp(tg,tt,la)); LO.append(np.interp(tg,tt,lo))
    return tg,np.array(LA).T,np.array(LO).T,np.full(n,1.0/n)
def rhumb(la1,lo1,la2,lo2,f):
    """points along the rhumb line at fraction f"""
    p1,p2=np.radians(la1),np.radians(la2); l1,l2=np.radians(lo1),np.radians(lo2)
    psi=lambda p: np.log(np.tan(np.pi/4+p/2))
    p=p1+f*(p2-p1); l=l1+(psi(p)-psi(p1))/(psi(p2)-psi(p1)+1e-15)*(l2-l1) if abs(p2-p1)>1e-9 else l1+f*(l2-l1)
    return np.degrees(p),np.degrees(l)
def t_viirs(step=20.0):
    tg=grid(step)
    R=json.load(open(f'{REPO}/experiments/E05_viirs_pixel_consistency/route_pre_pixel.json'))
    rt=np.array(R['times']); rc=np.array(R['coords'])   # (lon,lat)
    keep=rt<PIXEL[0]
    tt0=np.r_[T_START,rt[keep],PIXEL[0]]; la0=np.r_[RADAR[0],rc[keep,1],PIXEL[1]]; lo0=np.r_[RADAR[1],rc[keep,0],PIXEL[2]]
    E=json.load(open(f'{REPO}/experiments/E05_viirs_pixel_consistency/results.json'))
    LA=[];LO=[]
    for key in ('raw_LNAV','raw_CTT','parallax_LNAV','parallax_CTT'):
        el,eo=E[key]['end_lat'],E[key]['end_lon']
        post=tg>PIXEL[0]; f=(tg[post]-PIXEL[0])/(T_END-PIXEL[0])
        pl,po=rhumb(PIXEL[1],PIXEL[2],el,eo,f)
        la=np.empty_like(tg); lo=np.empty_like(tg)
        la[~post]=np.interp(tg[~post],tt0,la0); lo[~post]=np.interp(tg[~post],tt0,lo0); la[post]=pl; lo[post]=po
        LA.append(la); LO.append(lo)
    return tg,np.array(LA).T,np.array(LO).T,np.full(4,0.25)
if __name__=='__main__':
    tg,la,lo,w=t_post(); print(la.shape, la[0,:3], la[-1].min(), la[-1].max())
    tg,la,lo,w=t_viirs(); print(la.shape, la[::90,0], lo[::90,0])
