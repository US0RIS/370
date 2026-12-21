"""Class 2 (geostationary) and class 3 (radar/ADS-B notional coverage) helpers, plus a 0.1-deg land mask."""
import numpy as np, json, os, sys
sys.path.insert(0,'/home/user/370/experiments/E18_observation_gap')
from orbits import unit, R_E
from scipy.spatial import cKDTree
CACHE='/home/user/370/data/cache/e18'
# Geostationary imagers, March 2014 (sub-satellite longitude, IR nadir pixel km, full-disk repeat min). Positions from
# operator/WMO-OSCAR public listings (not re-fetched here; see README caveat).
GEO={'Meteosat-7':(57.5,5.0,30),'Kalpana-1':(74.0,8.0,30),'INSAT-3D':(82.0,4.0,30),'FY-2D':(86.5,5.0,60),
     'FY-2E':(105.0,5.0,60),'MTSAT-2':(145.0,4.0,60)}
RG=42164.0
def geo_vza(lat,lon):
    """returns dict name -> (vza deg, effective linear IR pixel km)"""
    u=unit(lat,lon); out={}
    for k,(ls,p0,_) in GEO.items():
        S=RG*np.array([np.cos(np.radians(ls)),np.sin(np.radians(ls)),0.0])
        d=S-R_E*u; rng=np.linalg.norm(d,axis=-1); cz=np.sum(d*u,-1)/rng
        vza=np.degrees(np.arccos(np.clip(cz,-1,1)))
        pix=np.where(cz>0.05,p0*(rng/35786.0)/np.sqrt(np.clip(cz,0.05,1)),np.inf)
        out[k]=(vza,pix)
    return out
# Approximate surveillance radar sites relevant to the 18:22-00:19 region (published locations of military/ATC radars;
# coordinates to ~0.05 deg; compiled list, see README). Range: 250 NM radar horizon for a target at ~FL350.
RADARS={'Western Hill (Penang) MY':(5.42,100.25),'Kota Bharu MY':(6.17,102.29),'Kuala Lumpur MY':(2.75,101.71),
        'Phuket TH':(8.11,98.31),'Surat Thani TH':(9.13,99.14),'Sabang ID':(5.88,95.32),'Lhokseumawe ID':(5.18,97.15),
        'Medan ID':(3.56,98.67),'Car Nicobar IN':(9.15,92.82),'Port Blair IN':(11.64,92.73),'Campbell Bay IN':(7.00,93.92),
        'Colombo LK':(7.18,79.88),'Male MV':(4.19,73.53),'Diego Garcia':(-7.31,72.41),'Learmonth AU':(-22.24,114.09),
        'Port Hedland AU':(-20.38,118.63),'Perth AU':(-31.94,115.97)}
RANGE_KM=463.0
def radar_sites_cov(lat,lon,rng=RANGE_KM):
    u=unit(lat,lon); m=np.zeros(np.shape(lat),bool)
    for k,(a,b) in RADARS.items():
        m|=R_E*np.arccos(np.clip(np.sum(u*unit(a,b),-1),-1,1))<=rng
    return m
# JORN Laverton (WA) notional fan: 1000-3000 km, azimuth 270-360 deg (W to N) -- notional only.
JORN_TX=(-28.33,122.0)
def jorn_cov(lat,lon):
    la1,lo1=np.radians(JORN_TX); la2,lo2=np.radians(lat),np.radians(lon)
    d=R_E*np.arccos(np.clip(np.sin(la1)*np.sin(la2)+np.cos(la1)*np.cos(la2)*np.cos(lo2-lo1),-1,1))
    az=np.degrees(np.arctan2(np.sin(lo2-lo1)*np.cos(la2),np.cos(la1)*np.sin(la2)-np.sin(la1)*np.cos(la2)*np.cos(lo2-lo1)))%360
    return (d>=1000)&(d<=3000)&(az>=270)
def land_mask():
    f=f'{CACHE}/landmask_0p1.npz'
    if os.path.exists(f): z=np.load(f); return z['m'],z['coast']
    import shapely
    from shapely.geometry import shape
    geoms=[]
    for fn in ('ne_10m_land','ne_10m_minor_islands'):
        for ft in json.load(open(f'/home/user/370/data/cache/ne/{fn}.geojson'))['features']:
            g=shape(ft['geometry']); geoms.extend(list(g.geoms) if hasattr(g,'geoms') else [g])
    lat=np.arange(-89.95,90,0.1); lon=np.arange(-179.95,180,0.1); LO,LA=np.meshgrid(lon,lat)
    m=np.zeros(LA.shape,bool)
    tree=shapely.STRtree(geoms)
    for g in geoms:
        x0,y0,x1,y1=g.bounds
        i0,i1=int((y0+90)/0.1),int((y1+90)/0.1)+1; j0,j1=int((x0+180)/0.1),int((x1+180)/0.1)+1
        sub=shapely.contains_xy(g,LO[i0:i1,j0:j1],LA[i0:i1,j0:j1]); m[i0:i1,j0:j1]|=sub
        if True:  # always mark the cell holding a representative point (keeps atolls/islets smaller than a cell)
            c=g.representative_point(); m[min(int((c.y+90)/0.1),1799),min(int((c.x+180)/0.1),3599)]=True
    coast=np.c_[LA[m],LO[m]]
    np.savez_compressed(f,m=m,coast=coast); return m,coast
_KD=None
def dist_to_land(lat,lon):
    global _KD
    if _KD is None:
        m,coast=land_mask(); _KD=cKDTree(unit(coast[:,0],coast[:,1]))
    d,_=_KD.query(unit(np.ravel(lat),np.ravel(lon))); return (2*R_E*np.arcsin(np.clip(d/2,0,1))).reshape(np.shape(lat))
def is_land(lat,lon):
    m,_=land_mask(); i=np.clip(((np.asarray(lat)+90)/0.1).astype(int),0,1799); j=np.clip(((np.asarray(lon)+180)%360/0.1).astype(int),0,3599); return m[i,j]
if __name__=='__main__':
    m,c=land_mask(); print('land cells',m.sum(), 'Cocos land?',is_land(-12.19,96.83),'dist Cocos->(-20,93) km',dist_to_land(-20,93))
    print({k:(round(float(v[0]),1),round(float(v[1]),1)) for k,v in geo_vza(np.array(-30.0),np.array(92.0)).items()})
