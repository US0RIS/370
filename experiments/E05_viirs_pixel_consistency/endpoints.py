import sys, json; sys.path.insert(0,'src')
import numpy as np
from flight import Wind, Declination, propagate, MODES
w=Wind(); d=Declination(); r=json.load(open('experiments/E05_viirs_pixel_consistency/results.json'))
hms=lambda h,m,s,dd=0:dd*86400+h*3600+m*60+s
T=[hms(18,55,37.06),hms(0,19,29.4,1)]
for k,v in r.items():
    p,mode=k.split('_'); plat,plon={'raw':(5.3686,94.1292),'parallax':(5.3572,94.2083)}[p]
    o=propagate(np.array([plat]),np.array([plon]),MODES.index(mode),v['param'],v['mach'],v['fl'],T[0],T,w,d,dt=60.)
    v['end_lat'],v['end_lon']=float(o['lat'][-1,0]),float(o['lon'][-1,0]); print(k,round(v['chi2'],2),round(v['end_lat'],2),round(v['end_lon'],2))
json.dump(r,open('experiments/E05_viirs_pixel_consistency/results.json','w'),indent=1)
