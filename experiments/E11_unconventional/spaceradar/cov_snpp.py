import sys, numpy as np, json
sys.path.insert(0,'.')
from coverage import run, sat_track, min_offset
import envelope as E
tmpl=dict(inc=98.74,ecc=0.00012,argp=90.0,bstar=1e-4)
x=np.load('snpp_fit.npy'); out=[]
run('SNPP VIIRS (3040 km swath)',tmpl,x,1520.0,out)
# time-resolved: when is posterior (A) inside VIIRS swath
tr=sat_track(tmpl,x)
T,LA,LO,WT=E.env_A()
for tg,la,lo,wt in zip(T,LA,LO,WT):
    for i in range(0,len(tg),5):
        d,ts=min_offset(tr,tg[i],la[i],lo[i])
        f=(wt*(d<=1520)).sum()/wt.sum()
        if f>0: print('%.2f h frac-in-swath %.2f'%(tg[i]/3600,f))
    break
json.dump(out,open('coverage_snpp.json','w'),indent=1)
