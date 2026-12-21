"""For each E02 posterior sample: time at which the SSMIS (DMSP) swath recorded the cell the aircraft occupied, and
the aircraft-minus-satellite time offset; summary of where/when DMSP imaged the aircraft position."""
import numpy as np, sys, json
sys.path.insert(0,'.')
import envelope as E
R=np.load('/home/user/370/data/cache/imerg/imerg_cells_20140307.npy'); r=R[R[:,0]==5]
LAT0,LON0=-45.0,50.0
from collections import defaultdict
best=[]
T,LA,LO,WT=E.env_A()
# map: cell -> list of obs times
key=(np.round((r[:,1]-LAT0-0.05)/0.1).astype(int))*1000+np.round((r[:,2]-LON0-0.05)/0.1).astype(int)
d=defaultdict(list)
for k,t in zip(key,r[:,3]): d[k].append(t)
rows=[]
for tg,la,lo,wt in zip(T,LA,LO,WT):
    for s in range(la.shape[1]):
        ii=np.round((la[:,s]-LAT0-0.05)/0.1).astype(int); jj=np.round((lo[:,s]-LON0-0.05)/0.1).astype(int)
        bestdt=None
        for k,(i,j,t) in enumerate(zip(ii,jj,tg)):
            for to in d.get(i*1000+j,[]):
                dt=t-to
                if bestdt is None or abs(dt)<abs(bestdt[0]): bestdt=(dt,to,la[k,s],lo[k,s])
        if bestdt: rows.append((wt[s],)+bestdt)
rows=np.array(rows); w=rows[:,0]/rows[:,0].sum()
print('samples with a DMSP-observed coincidence:',len(rows))
print('|dt| percentiles (s) 50/90/99:',np.percentile(np.abs(rows[:,1]),[50,90,99]))
print('satellite obs time (UTC h) percentiles 5/50/95:',np.percentile(rows[:,2]/3600,[5,50,95]))
print('aircraft lat at coincidence 5/50/95:',np.percentile(rows[:,3],[5,50,95]),' lon:',np.percentile(rows[:,4],[5,50,95]))
np.save('/home/user/370/data/cache/imerg/dmsp_coincidences.npy',rows)
