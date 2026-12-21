"""Fit an SGP4 orbit (RAAN, mean anomaly, mean motion free; i, e, argp, B* from a template TLE) to ground-track
centre-line points (t [s since 2014-03-07 00:00 UTC], lat, lon) derived from IMERG swath observation times."""
import numpy as np
from sgp4.api import Satrec, WGS72
from scipy.optimize import least_squares
EPOCH_JD=2456723.5   # 2014-03-07 00:00 UTC
def gmst(jd):
    T=(jd-2451545.0)/36525.0
    g=280.46061837+360.98564736629*(jd-2451545.0)+0.000387933*T*T-T**3/38710000.0
    return np.radians(g%360.0)
def make(tmpl, raan, ma, n_revday):
    s=Satrec(); 
    s.sgp4init(WGS72,'i',99999,EPOCH_JD-2433281.5,tmpl['bstar'],0.0,0.0,tmpl['ecc'],np.radians(tmpl['argp']),
               np.radians(tmpl['inc']),np.radians(ma%360),n_revday*2*np.pi/1440.0,np.radians(raan%360))
    return s
def subpoint(s, t):
    t=np.atleast_1d(t).astype(float); jd=EPOCH_JD+np.floor(t/86400); fr=(t%86400)/86400
    e,r,v=s.sgp4_array(jd,fr); 
    th=gmst(jd+fr); x=r[:,0]*np.cos(th)+r[:,1]*np.sin(th); y=-r[:,0]*np.sin(th)+r[:,1]*np.cos(th); z=r[:,2]
    lon=np.degrees(np.arctan2(y,x)); p=np.hypot(x,y)
    lat=np.degrees(np.arctan2(z,p*(1-0.00669438)))  # geodetic approx (first-order)
    h=np.sqrt(x*x+y*y+z*z)-6378.137*(1-0.0033528*np.sin(np.radians(lat))**2)
    return lat,lon,h,e
def gcdist(la1,lo1,la2,lo2):
    la1,lo1,la2,lo2=map(np.radians,(la1,lo1,la2,lo2))
    a=np.sin((la2-la1)/2)**2+np.cos(la1)*np.cos(la2)*np.sin((lo2-lo1)/2)**2
    return 2*6371.0*np.arcsin(np.sqrt(np.clip(a,0,1)))
def fit(tmpl, t, lat, lon, n0, grid=36):
    def res(p):
        s=make(tmpl,*p); la,lo,_,_=subpoint(s,t)
        dlo=(lo-lon+180)%360-180
        return np.r_[la-lat, dlo*np.cos(np.radians(lat))]
    best=None
    for raan in np.linspace(0,360,grid,endpoint=False):
        for ma in np.linspace(0,360,grid,endpoint=False):
            r=res((raan,ma,n0)); c=np.sum(r*r)
            if best is None or c<best[0]: best=(c,raan,ma)
    sol=least_squares(res,(best[1],best[2],n0),x_scale=(1,1,0.001))
    r=sol.fun.reshape(2,-1)*111.2
    return sol.x, np.sqrt(np.mean(r[0]**2+r[1]**2)), sol
