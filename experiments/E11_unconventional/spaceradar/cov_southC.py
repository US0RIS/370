import numpy as np, sys, json
sys.path.insert(0,'.')
from coverage import sat_track, min_offset
import envelope as E
out={}
ct,cp=E.env_C(step=60.0)
for name,tm,fn,half in [('TRMM_PR',dict(inc=34.9592,ecc=0.0000368,argp=254.9765,bstar=0.26352e-3),'trmm_fit.npy',123.5),
                        ('SNPP_VIIRS',dict(inc=98.74,ecc=0.00012,argp=90.0,bstar=1e-4),'snpp_fit.npy',1520.0)]:
    tr=sat_track(tm,np.load(fn))
    for lab,cond in [('southern_branch_lat<0',lambda p:p[:,0]<0),('lat<8N_and_after_19:41',None)]:
        best=(np.inf,None)
        for t,p in zip(ct,cp):
            if len(p)==0: continue
            if cond is not None: q=p[cond(p)]
            else:
                if t<19*3600+41*60: continue
                q=p[p[:,0]<8]
            if len(q)==0: continue
            d,_=min_offset(tr,t,q[:,0],q[:,1],win=60.0)
            k=np.argmin(d)
            if d[k]<best[0]: best=(float(d[k]),(round(t/3600,3),float(q[k,0]),float(q[k,1])))
        out[f'{name}:{lab}']={'min_nadir_km':round(best[0],1),'half_swath_km':half,'at(t_h,lat,lon)':best[1]}
print(json.dumps(out,indent=1)); json.dump(out,open('coverage_ringC_south.json','w'),indent=1)
