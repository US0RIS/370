import sys; sys.path.insert(0,'src'); sys.path.insert(0,'experiments/E04_tphase_scan')
import numpy as np
exec(open('experiments/E04_tphase_scan/run.py').read().split('results = {}')[0])
j=np.argmin(abs(lats+29.75)); t0=1470.0
print('candidate source', lats[j], lons[j])
for k in STA:
    ta=t0+TT[k][j]; t,r=series[k]; m=(t>ta-200)&(t<ta+300)
    i=np.nanargmax(np.where(m,r,np.nan))
    print(f'{k}: dist={TT[k][j]*1.485:.0f} km  pred arrival {ta/60:.2f} min after 00:00 ({int(ta//3600):02d}:{int(ta%3600//60):02d}:{int(ta%60):02d}); max STA/LTA in +-200/300 s window={r[i]:.2f} at {t[i]-ta:+.0f}s; day-99.9pct={np.nanpercentile(r,99.9):.2f}')
# DGAR alone: rank of max in its window vs all windows of same length in its 2-h record
t,r=series['DGAR']
ta=t0+TT['DGAR'][j]; tol=0.02*TT['DGAR'][j]+20
w=int(2*tol+40); vals=np.array([np.nanmax(r[i:i+w]) for i in range(300,len(r)-w,10)])
m=(t>=ta-tol)&(t<ta+tol+40); v=np.nanmax(r[m])
print('DGAR window max',v,'fraction of DGAR windows exceeding:',np.mean(vals>=v))
# where are the strongest DGAR transients?
order=np.argsort(-np.nan_to_num(r))[:2000]
peaks=[]
for i in order:
    if all(abs(t[i]-p)>120 for p,_ in peaks): peaks.append((t[i],r[i]))
    if len(peaks)>=8: break
for p,v in sorted(peaks): print('DGAR peak at %02d:%02d:%02d  STA/LTA=%.1f'%(p//3600,p%3600//60,p%60,v))
for k in ('COCO','AIS'):
    t,r=series[k]; m=(t>3000)&(t<4200)
    print(k,'max STA/LTA 00:50-01:10:',np.nanmax(r[m]))
