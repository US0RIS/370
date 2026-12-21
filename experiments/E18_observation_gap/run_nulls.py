"""Null distributions N1 (time shift), N2/N2b (random flight-like tracks), N3 (real 2014 long-haul overwater routes)."""
import numpy as np, json, sys, time
sys.path.insert(0,'/home/user/370/experiments/E18_observation_gap')
import constellation as C, engine as E, trajectories as TR, geo_radar as G
from orbits import unit, R_E
from sunmoon import sun_elev
OUT='/home/user/370/experiments/E18_observation_gap'
T0,T1=TR.T_START,TR.T_END; DUR=T1-T0
def summarize(ev,t0,t1,W=None,nightlight=False):
    F=[];Gm=[];N=[]
    for e in ev:
        et=e[:,0] if not nightlight else e[e[:,3]>0,0]
        f,g,n=E.metrics(et,t0,t1); F.append(f);Gm.append(g);N.append(n)
    F,Gm,N=map(np.array,(F,Gm,N))
    if W is None: return F,Gm,N
    return float(np.sum(W*F)),float(np.sum(W*Gm)),float(np.sum(W*N))
def cls23(tg,LA,LO,step=3):
    la,lo=LA[::step],LO[::step]
    gv=G.geo_vza(la,lo); vmin=np.min([v[0] for v in gv.values()],0)
    return (vmin<=60).mean(0),(G.dist_to_land(la,lo)<=G.RANGE_KM).mean(0)
def run_N1():
    tg,LA,LO,W=TR.t_post(100,seed=1); tv,LV,LOV,WV=TR.t_viirs()
    starts=np.arange(-6*86400,8*86400,1800.0)
    rows=[]
    t_=time.time()
    for s in starts:
        d=s-T0
        ev,_=E.class1_events(tg+d,LA,LO); F,Gm,N=summarize(ev,T0+d,T1+d,W); FL,GL,NL=summarize(ev,T0+d,T1+d,W,True)
        evv,_=E.class1_events(tv+d,LV,LOV); Fv,Gv,Nv=summarize(evv,T0+d,T1+d,WV)
        se=sun_elev(tg[::30,None]+d,LA[::30],LO[::30]); night=float((se<-6).all())
        rows.append([s,F,Gm,N,FL,GL,NL,Fv,Gv,Nv,night,float((se<-6).mean())])
    R=np.array(rows); np.save(f'/home/user/370/data/cache/e18/N1.npy',R); print('N1 done',time.time()-t_,flush=True)
    return R
def random_tracks(box,n,rng,step=20.0):
    la0,la1,lo0,lo1=box; tg=np.arange(0,DUR+0.1,step); out_la=[];out_lo=[]
    v=480*1.852/3600.0  # km/s
    while len(out_la)<n:
        m=4*n
        z=rng.uniform(np.sin(np.radians(la0)),np.sin(np.radians(la1)),m); la=np.degrees(np.arcsin(z))
        span=(lo1-lo0)%360 or 360; lo=lo0+rng.uniform(0,span,m)
        hd=np.radians(rng.uniform(0,360,m)); dd=(v*tg)[:,None]/R_E
        p1=np.radians(la)[None]; l1=np.radians(lo)[None]
        p2=np.arcsin(np.sin(p1)*np.cos(dd)+np.cos(p1)*np.sin(dd)*np.cos(hd)[None])
        l2=l1+np.arctan2(np.sin(hd)[None]*np.sin(dd)*np.cos(p1),np.cos(dd)-np.sin(p1)*np.sin(p2))
        LAt=np.degrees(p2); LOt=(np.degrees(l2)+180)%360-180
        water=1-G.is_land(LAt[::3],LOt[::3]).mean(0)
        ok=np.nonzero(water>=0.95)[0]
        for j in ok:
            if len(out_la)<n: out_la.append(LAt[:,j]); out_lo.append(LOt[:,j])
    return tg,np.array(out_la).T,np.array(out_lo).T
BASINS={'IndianOcean':(-50,25,20,120),'SouthPacific':(-50,0,150,290),'SouthAtlantic':(-50,0,-60,20)}
def run_N2(n=1500):
    rng=np.random.default_rng(7); res={}
    lst0=(T0/3600+96.5/15)%24   # MH370 local solar time at the 18:22 start (h)
    for b,box in BASINS.items():
        tg,LA,LO=random_tracks(box,n,rng)
        ev,_=E.class1_events(tg+T0,LA,LO); F,Gm,N=summarize(ev,T0,T1)
        FL,GL,NL=summarize(ev,T0,T1,nightlight=True)
        g60,l250=cls23(tg,LA,LO); dl=G.dist_to_land(LA[::30],LO[::30]).min(0)
        # N2b: shift each track's UTC so its start local solar time equals MH370's (binned to 10 min)
        lst=(T0/3600+LO[0]/15)%24; sh=((lst0-lst+12)%24-12)*3600; shb=np.round(sh/600)*600
        Fb=np.zeros(n);Gb=np.zeros(n);Nb=np.zeros(n)
        for s in np.unique(shb):
            m=shb==s; evb,_=E.class1_events(tg+T0+s,LA[:,m],LO[:,m]); f,g,nn=summarize(evb,T0+s,T1+s); Fb[m]=f;Gb[m]=g;Nb[m]=nn
        res[b]=dict(F=F,G=Gm,N=N,FL=FL,GL=GL,g60=g60,l250=l250,Fb=Fb,Gb=Gb,Nb=Nb,mindist_land=dl,lat0=LA[0],lon0=LO[0],latm=LA[len(tg)//2],lonm=LO[len(tg)//2])
        print('N2',b,'F10 median',np.median(F),'Gmax median',np.median(Gm),flush=True)
    np.save('/home/user/370/data/cache/e18/N2.npy',res,allow_pickle=True); return res
AP={'PER':(-31.94,115.97),'JNB':(-26.13,28.24),'KUL':(2.75,101.71),'MRU':(-20.43,57.68),'SIN':(1.36,103.99),'SYD':(-33.95,151.18),
    'SCL':(-33.39,-70.79),'AKL':(-37.01,174.79),'EZE':(-34.82,-58.54),'DXB':(25.25,55.36),'GRU':(-23.43,-46.47),'CGK':(-6.13,106.66),'JED':(21.68,39.16)}
ROUTES=[('PER','JNB'),('KUL','MRU'),('PER','MRU'),('SIN','JNB'),('SYD','JNB'),('SYD','SCL'),('AKL','SCL'),('AKL','EZE'),('PER','DXB'),
        ('JNB','GRU'),('SIN','PER'),('KUL','PER'),('CGK','JED')]
def gc_points(a,b,f):
    p1,l1=np.radians(a); p2,l2=np.radians(b)
    u1=np.array([np.cos(p1)*np.cos(l1),np.cos(p1)*np.sin(l1),np.sin(p1)]); u2=np.array([np.cos(p2)*np.cos(l2),np.cos(p2)*np.sin(l2),np.sin(p2)])
    om=np.arccos(np.dot(u1,u2)); u=(np.sin((1-f)*om)[:,None]*u1+np.sin(f*om)[:,None]*u2)/np.sin(om)
    return np.degrees(np.arcsin(u[:,2])),np.degrees(np.arctan2(u[:,1],u[:,0])),om*R_E
def run_N3():
    tg=np.arange(0,DUR+0.1,20.0); L=480*1.852/3600*DUR; LA=[];LO=[];names=[];dropped=[]
    for a,b in ROUTES:
        for x,y in ((a,b),(b,a)):
            _,_,D=gc_points(AP[x],AP[y],np.array([0.5]))
            if D<L: dropped.append(f'{x}-{y} ({D:.0f} km < {L:.0f} km)'); continue
            f=0.5+(tg/DUR-0.5)*L/D; la,lo,_=gc_points(AP[x],AP[y],f); LA.append(la); LO.append(lo); names.append(f'{x}-{y}')
    LA=np.array(LA).T; LO=np.array(LO).T
    starts=np.arange(-6*86400,8*86400,1800.0); F=[];Gm=[];N=[]
    for s in starts:
        ev,_=E.class1_events(tg+s,LA,LO); f,g,n=summarize(ev,s,s+DUR); F.append(f);Gm.append(g);N.append(n)
    g60,l250=cls23(tg,LA,LO)
    res=dict(names=names,dropped=dropped,starts=starts,F=np.array(F),G=np.array(Gm),N=np.array(N),g60=g60,l250=l250)
    np.save('/home/user/370/data/cache/e18/N3.npy',res,allow_pickle=True); print('N3 done',dropped,flush=True); return res
if __name__=='__main__':
    which=sys.argv[1:] or ['N1','N2','N3']
    if 'N3' in which: run_N3()
    if 'N2' in which: run_N2()
    if 'N1' in which: run_N1()
