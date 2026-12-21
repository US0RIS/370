"""H164: XBT casts (ships of opportunity) in WOD 2014 near the MH370 corridor, 6-10 March 2014.
Reports each cruise's casts within the corridor box and the distance from the E02 posterior paths at the same time."""
import sys, numpy as np, netCDF4 as nc, datetime as dt
sys.path.insert(0,'/home/user/370/experiments/E11_unconventional/spaceradar')
import envelope as E
from orbitfit import gcdist
d=nc.Dataset('/home/user/370/data/cache/wod/wod_xbt_2014.nc')
t=d['time'][:]; lat=d['lat'][:]; lon=d['lon'][:]
T0=(dt.datetime(2014,3,7)-dt.datetime(1770,1,1)).days
ts=(t-T0)*86400.0
sel=np.nonzero((ts>-86400)&(ts<3*86400)&(lat>-45)&(lat<15)&(lon>75)&(lon<115))[0]
print('casts 6-10 Mar in 45S-15N 75-115E:',len(sel))
def s(v,i):
    x=d[v][i]
    try: return b''.join(x.compressed()).decode() if hasattr(x,'compressed') else str(x)
    except Exception: return str(x)
T,LA,LO,WT=E.env_A()
tg=T[0]; la=np.concatenate(LA,1); lo=np.concatenate(LO,1); w=np.concatenate(WT)
for i in sel:
    pl=s('Platform',i) if 'Platform' in d.variables else ''
    cr=s('WOD_cruise_identifier',i)
    line='%s %s  %s UTC  %.2f %.2f'%(cr,pl[:30],(dt.datetime(2014,3,7)+dt.timedelta(seconds=float(ts[i]))).strftime('%m-%d %H:%M'),lat[i],lon[i])
    if tg[0]<=ts[i]<=tg[-1]:
        k=np.argmin(np.abs(tg-ts[i])); dd=gcdist(lat[i],lon[i],la[k],lo[k])
        line+='  dist to posterior at that time: min %.0f km, weighted median %.0f km'%(dd.min(),np.median(dd))
    # distance to posterior END points (00:19)
    de=gcdist(lat[i],lon[i],la[-3],lo[-3]); line+=' | to end-point cloud: min %.0f km'%de.min()
    print(line)
