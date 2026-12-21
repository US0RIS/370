"""Coverage engine: class-1 events along trajectories and the FREEZE metrics."""
import numpy as np, sys
sys.path.insert(0,'/home/user/370/experiments/E18_observation_gap')
from orbits import unit
import constellation as C
from sunmoon import sun_elev
WIN=357.0*60
def class1_events(tg,LA,LO,platforms=None):
    """tg (T,), LA/LO (T,N). Returns list per path of arrays (t_event, platform_idx, cross_km, nightlight_flag)."""
    platforms=platforms or list(C.PLATFORMS)
    U=unit(LA,LO); N=LA.shape[1]; rows=[]
    for pi,p in enumerate(platforms):
        ni,te,cr=C.events(p,tg,U)
        if len(ni)==0: continue
        k=np.clip(np.searchsorted(tg,te),0,len(tg)-1)
        la=LA[k,ni]; lo=LO[k,ni]
        nl=C.PLATFORMS[p][3] & (sun_elev(te,la,lo)<-6.0)
        rows.append(np.c_[ni,te,np.full(len(ni),pi),cr,nl])
    R=np.vstack(rows) if rows else np.zeros((0,5))
    return [R[R[:,0]==j][:,1:] for j in range(N)],platforms
def metrics(ev_t,t0,t1,tau=600.0):
    """ev_t: event times for one path. Returns F10, Gmax (min), N."""
    e=np.sort(ev_t[(ev_t>=t0)&(ev_t<=t1)])
    b=np.r_[t0,e,t1]; gmax=np.max(np.diff(b))/60.0
    if len(e)==0: f=0.0
    else:
        # union of [e-tau, e+tau] within window
        iv=np.c_[np.maximum(e-tau,t0),np.minimum(e+tau,t1)]; tot=0.0; cs,ce=iv[0]
        for s,en in iv[1:]:
            if s<=ce: ce=max(ce,en)
            else: tot+=ce-cs; cs,ce=s,en
        tot+=ce-cs; f=tot/(t1-t0)
    return f,gmax,len(e)
def since_until(ev_t,tmin,t0,t1):
    """time since last / until next event (min) for each minute tmin; censored at window edges (returns nan if none)."""
    e=np.sort(ev_t[(ev_t>=t0)&(ev_t<=t1)])
    s=np.full(len(tmin),np.nan); u=np.full(len(tmin),np.nan)
    if len(e):
        k=np.searchsorted(e,tmin,side='right')
        ok=k>0; s[ok]=(tmin[ok]-e[k[ok]-1])/60
        ok2=k<len(e); u[ok2]=(e[k[ok2]]-tmin[ok2])/60
    return s,u
