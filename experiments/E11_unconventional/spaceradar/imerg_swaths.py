"""Extract per-sensor swath observation times from IMERG V06 Late HQprecipSource / HQobservationTime
(pangeo-data GCS zarr, chunk_time). Output: table of cells (sensor, lat, lon, t_obs UTC seconds since 2014-03-07 00:00).
Codes (IMERG V06 tech doc): 1 TMI, 3 AMSR2, 5 SSMIS, 7 MHS, 11 ATMS, 20 SAPHIR (to be checked by latitude extent)."""
import numpy as np, numcodecs, os, sys, datetime as dt
C='/home/user/370/data/cache/imerg'
B='https://storage.googleapis.com/pangeo-data/gpm_imerg/late/chunk_time'
b=numcodecs.Blosc()
def dec(f,dtype,shape=None):
    a=np.frombuffer(b.decode(open(f,'rb').read()),dtype)
    return a.reshape(shape) if shape else a
def fetch(v,c):
    f=f'{C}/{v}_{c}'
    if not os.path.exists(f):
        os.system(f'curl -s -m 300 -o {f} "{B}/{v}/{c}.0.0"')
    return f
lat=dec(f'{C}/lat0','<f4'); lon=dec(f'{C}/lon0','<f4')
t=dec(f'{C}/time_5','<i8'); base=5*44170
T0=dt.datetime(2014,3,7)
def load(chunks=(30165,30166,30167,30168), latlim=(-45,25), lonlim=(50,130)):
    li=(lat>=latlim[0])&(lat<=latlim[1]); lj=(lon>=lonlim[0])&(lon<=lonlim[1])
    rows=[]
    for c in chunks:
        S=dec(fetch('HQprecipSource',c),'<i2',(8,1800,3600)); M=dec(fetch('HQobservationTime',c),'<i2',(8,1800,3600))
        for k in range(8):
            idx=c*8+k; centre=dt.datetime(2000,6,1,0,15)+dt.timedelta(minutes=int(t[idx-base]))
            start=centre-dt.timedelta(minutes=15)
            s=S[k][np.ix_(li,lj)]; m=M[k][np.ix_(li,lj)]
            ii,jj=np.nonzero(s>0)
            ts=(start-T0).total_seconds()+60.0*m[ii,jj]+30.0   # minute resolution -> centre of minute
            rows.append(np.c_[s[ii,jj],lat[li][ii],lon[lj][jj],ts,np.full(ii.size,(start-T0).total_seconds())])
    return np.vstack(rows)
if __name__=='__main__':
    R=load()
    np.save('/home/user/370/data/cache/imerg/imerg_cells_20140307.npy',R)
    for code in np.unique(R[:,0]):
        r=R[R[:,0]==code]
        print(int(code), len(r), 'lat range %.1f..%.1f'%(r[:,1].min(),r[:,1].max()),
              'HQobsTime min..max (min) %.0f..%.0f'%(((r[:,3]-30-r[:,4])/60).min(),((r[:,3]-30-r[:,4])/60).max()))
