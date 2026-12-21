"""Segment sensor swaths into passes and derive ground-track centre lines (lat, lon, t) from swath edges."""
import numpy as np
R=np.load('/home/user/370/data/cache/imerg/imerg_cells_20140307.npy')
def passes(code, gap=600):
    r=R[R[:,0]==code]; r=r[np.argsort(r[:,3])]
    br=np.r_[0,np.nonzero(np.diff(r[:,3])>gap)[0]+1,len(r)]
    return [r[br[i]:br[i+1]] for i in range(len(br)-1)]
def centreline(p, dlat=0.5):
    out=[]
    for la in np.arange(p[:,1].min(),p[:,1].max(),dlat):
        q=p[(p[:,1]>=la)&(p[:,1]<la+dlat)]
        if len(q)<20: continue
        lo=q[:,2]; 
        # swath may wrap? region 50-130 E only
        c=0.5*(np.percentile(lo,0.5)+np.percentile(lo,99.5))
        w=np.percentile(lo,99.5)-np.percentile(lo,0.5)
        near=q[np.abs(lo-c)<0.3]
        tc=np.median(near[:,3]) if len(near) else np.nan
        out.append((la+dlat/2,c,w*111*np.cos(np.radians(la+dlat/2)),tc))
    return np.array(out)
if __name__=='__main__':
    names={1:'TMI',3:'AMSR2',5:'SSMIS',7:'MHS',11:'ATMS',20:'SAPHIR'}
    for code in [1]:
        for p in passes(code):
            cl=centreline(p)
            print(names[code],'t %.2f-%.2f h'%(p[:,3].min()/3600,p[:,3].max()/3600),'n',len(p),
                  'lat %.1f..%.1f lon %.1f..%.1f'%(p[:,1].min(),p[:,1].max(),p[:,2].min(),p[:,2].max()))
            for row in cl[::8]: print('   lat %6.2f lon %7.2f width %5.0f km t %.3f h'%(row[0],row[1],row[2],row[3]/3600))
