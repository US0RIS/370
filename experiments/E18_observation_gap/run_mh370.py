"""Positive controls, then MH370 class 1-4 values for T_post and T_viirs (FREEZE metrics)."""
import numpy as np, json, sys
sys.path.insert(0,'/home/user/370/experiments/E18_observation_gap')
import constellation as C, engine as E, trajectories as TR, geo_radar as G
from orbits import unit
from sunmoon import sun_elev, moon_elev, moon_illum
out={}
hm=lambda s: '%02d:%02d:%02d'%((s//3600)%24,(s%3600)//60,s%60)
# ---- positive controls ----
pc={}
tt=np.arange(18*3600,20*3600,10.0)
ni,te,cr=C.events('SNPP',tt,unit(np.array([5.3686]),np.array([94.1292])))
pc['SNPP_pixel']=[dict(t=hm(x),cross_km=round(float(c),0)) for x,c in zip(te,cr)]
tg,LA,LO,W=TR.t_post(200)
for p,lo_,hi_ in (('F15',20.45,20.65),('NOAA-18 (tentative)',20.7,20.9),('F16',22.3,22.5),('F17',23.3,23.5)):
    ni,te,cr=C.events(p,tg,unit(LA,LO)); k=(te>lo_*3600-900)&(te<hi_*3600+900)
    pc[p]=dict(frac_paths=float(len(np.unique(ni[k]))/LA.shape[1]),t_range=[hm(te[k].min()),hm(te[k].max())],median_cross_km=float(np.median(np.abs(cr[k]))))
out['positive_controls']=pc; print(json.dumps(pc))
# ---- MH370 ----
T0,T1=TR.T_START,TR.T_END
tmin=np.arange(T0,T1+1,60.0)
def evaluate(name,tg,LA,LO,W):
    ev,plats=E.class1_events(tg,LA,LO)
    res={}
    for cls in ('1','1L'):
        F=[];Gm=[];N=[];S=[];U=[]
        for e in ev:
            et=e[:,0] if cls=='1' else e[e[:,3]>0,0]
            f,g,n=E.metrics(et,T0,T1); F.append(f);Gm.append(g);N.append(n)
            s,u=E.since_until(et,tmin,T0,T1); S.append(s);U.append(u)
        F,Gm,N=map(np.array,(F,Gm,N)); S=np.array(S); U=np.array(U)
        res[cls]=dict(F10=float(np.sum(W*F)),Gmax_mean=float(np.sum(W*Gm)),Gmax_median=float(np.median(Gm)),N_mean=float(np.sum(W*N)),
                      P_no_event=float(np.sum(W*(N==0))),
                      since_last_median_min=[None if np.all(np.isnan(S[:,k])) else float(np.nanmedian(S[:,k])) for k in range(0,len(tmin),10)],
                      until_next_median_min=[None if np.all(np.isnan(U[:,k])) else float(np.nanmedian(U[:,k])) for k in range(0,len(tmin),10)])
    # per-platform event summary
    allev=np.vstack([np.c_[np.full(len(e),j),e] for j,e in enumerate(ev) if len(e)]) if any(len(e) for e in ev) else np.zeros((0,5))
    perp={}
    for pi,p in enumerate(plats):
        m=allev[:,2]==pi
        if m.any():
            js=np.unique(allev[m,0]).astype(int)
            perp[p]=dict(P_paths_imaged=float(W[js].sum()),t_range=[hm(allev[m,1].min()),hm(allev[m,1].max())],
                         t_median=hm(np.median(allev[m,1])),median_cross_km=float(np.median(np.abs(allev[m,3]))))
    res['per_platform']=perp
    # class 2/3 on 1-min grid
    la=np.array([np.interp(tmin,tg,LA[:,j]) for j in range(LA.shape[1])]).T; lo=np.array([np.interp(tmin,tg,LO[:,j]) for j in range(LO.shape[1])]).T
    gv=G.geo_vza(la,lo); vmin=np.min([v[0] for v in gv.values()],0); pmin=np.min([v[1] for v in gv.values()],0)
    best=np.array(list(gv))[np.argmin([v[0] for v in gv.values()],0)]
    res['2']=dict(frac_vza60=float(np.sum(W*(vmin<=60).mean(0))),frac_vza70=float(np.sum(W*(vmin<=70).mean(0))),
                  median_best_pixel_km=float(np.median(pmin)),median_min_vza=float(np.median(vmin)),
                  best_sat_share={k:float((best==k).mean()) for k in gv})
    rs=G.radar_sites_cov(la,lo); land=G.dist_to_land(la,lo)<=G.RANGE_KM; jn=G.jorn_cov(la,lo)
    last=lambda m: [float(np.sum(W*m[:,j])) for j in range(0)]
    def lastcov(m):
        # time (UTC) of last covered minute per path, weighted median
        idx=np.array([np.nonzero(m[:,j])[0].max() if m[:,j].any() else -1 for j in range(m.shape[1])])
        return hm(tmin[int(np.median(idx))]) if np.median(idx)>=0 else None
    res['3']=dict(frac_radar_sites=float(np.sum(W*rs.mean(0))),frac_any_land_250NM=float(np.sum(W*land.mean(0))),
                  frac_JORN_notional=float(np.sum(W*jn.mean(0))),last_minute_radar_sites=lastcov(rs),last_minute_land250=lastcov(land))
    # sun / moon along track
    se=sun_elev(tmin[:,None],la,lo); me=moon_elev(tmin[:,None],la,lo)
    res['illum']=dict(frac_sun_below_m6=float(np.sum(W*(se<-6).mean(0))),frac_moon_above_0=float(np.sum(W*(me>0).mean(0))),
                      moon_illum_frac=float(moon_illum(21*3600)[0]),first_sun_above_m6=hm(tmin[np.argmax(np.median(se,1)>-6)]) if (np.median(se,1)>-6).any() else None)
    out[name]=res; print(name,json.dumps({k:v for k,v in res.items()},default=str)[:3000])
    return ev
tg,LA,LO,W=TR.t_post(600); evp=evaluate('T_post',tg,LA,LO,W)
tg2,LA2,LO2,W2=TR.t_viirs(); evv=evaluate('T_viirs',tg2,LA2,LO2,W2)
# class 4
out['class4_inmarsat_handshakes_UTC']=['18:25:27-18:28:15 (log-on sequence)','19:41:00','20:41:02','21:41:24','22:41:19','23:14 (unanswered call)','00:10:58','00:19:29']
json.dump(out,open('/home/user/370/experiments/E18_observation_gap/mh370_values.json','w'),indent=1)
np.save('/home/user/370/data/cache/e18/mh370_post_events.npy',np.array([np.c_[np.full(len(e),j),e] for j,e in enumerate(evp)],dtype=object),allow_pickle=True)
