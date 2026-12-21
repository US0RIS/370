"""Own low-precision Sun and Moon ephemeris (JPL hosts are blocked). Sun: Astronomical Almanac low-precision formulae
(~0.01 deg). Moon: truncated Meeus ch.47 series (main longitude/latitude/distance terms, ~0.3 deg), topocentric parallax.
Time: seconds since 2014-03-07 00:00 UTC (TT-UT ~ 67 s ignored)."""
import numpy as np
JD0=2456723.5
D2R=np.pi/180
def _gmst(jd):
    d=jd-2451545.0; return ((280.46061837+360.98564736629*d)%360)*D2R
def sun_radec(t):
    jd=JD0+np.asarray(t)/86400; n=jd-2451545.0
    L=(280.460+0.9856474*n)%360; g=((357.528+0.9856003*n)%360)*D2R
    lam=(L+1.915*np.sin(g)+0.020*np.sin(2*g))*D2R; eps=(23.439-4e-7*n)*D2R
    return np.arctan2(np.cos(eps)*np.sin(lam),np.cos(lam)), np.arcsin(np.sin(eps)*np.sin(lam)), lam
def moon_ecl(t):
    jd=JD0+np.asarray(t)/86400; T=(jd-2451545.0)/36525
    Lp=218.3164477+481267.88123421*T; D=297.8501921+445267.1114034*T; M=357.5291092+35999.0502909*T
    Mp=134.9633964+477198.8675055*T; F=93.2720950+483202.0175233*T
    d,m,mp,f=[x*D2R for x in (D,M,Mp,F)]
    lon=Lp+6.288774*np.sin(mp)+1.274027*np.sin(2*d-mp)+0.658314*np.sin(2*d)+0.213618*np.sin(2*mp)-0.185116*np.sin(m) \
        -0.114332*np.sin(2*f)+0.058793*np.sin(2*d-2*mp)+0.057066*np.sin(2*d-m-mp)+0.053322*np.sin(2*d+mp)+0.045758*np.sin(2*d-m) \
        -0.040923*np.sin(m-mp)-0.034720*np.sin(d)-0.030383*np.sin(m+mp)
    lat=5.128122*np.sin(f)+0.280602*np.sin(mp+f)+0.277693*np.sin(mp-f)+0.173237*np.sin(2*d-f)+0.055413*np.sin(2*d-mp+f) \
        +0.046271*np.sin(2*d-mp-f)+0.032573*np.sin(2*d+f)
    dist=385000.56-20905.355*np.cos(mp)-3699.111*np.cos(2*d-mp)-2955.968*np.cos(2*d)-569.925*np.cos(2*mp)
    return (lon%360)*D2R, lat*D2R, dist
def moon_radec(t):
    lon,lat,dist=moon_ecl(t); jd=JD0+np.asarray(t)/86400; eps=(23.439-4e-7*(jd-2451545.0))*D2R
    x=np.cos(lat)*np.cos(lon); y=np.cos(lat)*np.sin(lon); z=np.sin(lat)
    y2=y*np.cos(eps)-z*np.sin(eps); z2=y*np.sin(eps)+z*np.cos(eps)
    return np.arctan2(y2,x), np.arcsin(z2), dist
def elev(ra,dec,t,lat,lon):
    jd=JD0+np.asarray(t)/86400; H=_gmst(jd)+np.radians(lon)-ra; la=np.radians(lat)
    return np.degrees(np.arcsin(np.sin(la)*np.sin(dec)+np.cos(la)*np.cos(dec)*np.cos(H)))
def sun_elev(t,lat,lon):
    ra,dec,_=sun_radec(t); return elev(ra,dec,t,lat,lon)
def moon_elev(t,lat,lon):
    ra,dec,dist=moon_radec(t); e=elev(ra,dec,t,lat,lon)
    return e-np.degrees(np.arcsin(6378.0/dist))*np.cos(np.radians(e))   # topocentric parallax
def moon_illum(t):
    _,_,ls=sun_radec(t); lon,lat,_=moon_ecl(t)
    psi=np.arccos(np.cos(lat)*np.cos(lon-ls)); return (1-np.cos(psi))/2, np.degrees((lon-ls)%(2*np.pi))
if __name__=='__main__':
    # checks: known phases (new moon 2014-03-01 08:00 UTC, first quarter 2014-03-08 13:27 UTC, full 2014-03-16 17:08 UTC)
    for lab,t in (('new 03-01 08:00',-6*86400+8*3600),('FQ 03-08 13:27',86400+13.45*3600),('full 03-16 17:08',9*86400+17.13*3600)):
        k,el=moon_illum(t); print(lab,'illum %.3f elong %.1f'%(k,el))
    for h in np.arange(18,25.5,0.5):
        t=h*3600; print('%5.1f UTC  sun@(-20,93) %6.1f  moon@(-20,93) %6.1f  moon@(-35,90) %6.1f  illum %.2f'%(h,sun_elev(t,-20,93),moon_elev(t,-20,93),moon_elev(t,-35,90),moon_illum(t)[0]))
