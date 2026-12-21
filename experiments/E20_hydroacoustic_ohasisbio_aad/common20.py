"""E20 shared definitions: receivers, great-circle paths, bathymetry, SOFAR-axis climatology, timing constants."""
import numpy as np, os, math, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + "/../..")
CACHE = f"{ROOT}/data/cache/e20"
sys.path.insert(0, HERE)
# Receivers. pos_src documents where each position comes from (grade).
#   OHASISBIO: SEANOE doi:10.17882/101039 'Network_Geometry' files (2016-2018 redeployments of the same named sites).
#   The 2014 deployment positions are NOT in any open file found here; same-site redeployments are typically within a few km,
#   but this is unverified (grade B). NCRO (North Crozet) does not appear in the 2016-18 geometry files: position UNKNOWN; the
#   2017 S-SWIR site is used only as a labelled proxy (grade D, could be off by several degrees).
#   AAD: positions of the 2014 MARs are not in the open metadata; the AAD record says sites 'correspond to sites used during
#   AAS Project 2683', whose 2004-2006 metadata give Kerguelen 62.6 S 81.26 E and Casey 63.8 S 111.75 E (grade C proxy).
#   IMOS / IMS reference receivers: E06 / E17 positions; HA01 from doi:10.17882/101039 geometry file (H01W1).
REC = {
    "MAD":     dict(lat=-26.084, lon=58.140, depth=1260, net="OHASISBIO", rec2014=True,  pos_src="SEANOE 101039, 2016 site 'MAD' (B)"),
    "SSEIR":   dict(lat=-33.514, lon=70.867, depth=1210, net="OHASISBIO", rec2014=True,  pos_src="SEANOE 101039, 2016-17 site 'S-SEIR' (B)"),
    "SWAMS":   dict(lat=-42.989, lon=74.850, depth=1160, net="OHASISBIO", rec2014=True,  pos_src="SEANOE 101039, 2016-17 'SW-AMS3' (B)"),
    "WKER":    dict(lat=-46.602, lon=60.547, depth=980,  net="OHASISBIO", rec2014=True,  pos_src="SEANOE 101039, 2016-17 'WKER2' (B)"),
    "NCRO":    dict(lat=-38.550, lon=52.879, depth=1150, net="OHASISBIO", rec2014=True,  pos_src="UNKNOWN; proxy = 2017 'S-SWIR' (D)"),
    "NEAMS":   dict(lat=-31.575, lon=83.241, depth=2760, net="OHASISBIO", rec2014=False, pos_src="SEANOE 101039, 2017 'NE-AMS' (B); NOT recording on 8 Mar 2014"),
    "KER14":   dict(lat=-62.60,  lon=81.26,  depth=None, net="AAD-SORP",  rec2014=True,  pos_src="proxy: AAS 2683 Kerguelen site (C)"),
    "CAS14":   dict(lat=-63.80,  lon=111.75, depth=None, net="AAD-SORP",  rec2014=True,  pos_src="proxy: AAS 2683 Casey site (C)"),
    "PC3315":  dict(lat=-31.86722, lon=115.00113, depth=None, net="IMOS", rec2014=True, pos_src="E06"),
    "KIM3250": dict(lat=-15.48337, lon=121.251,  depth=None, net="IMOS", rec2014=True, pos_src="E06"),
    "HA01":    dict(lat=-34.893, lon=114.154, depth=800, net="IMS", rec2014=True, pos_src="SEANOE 101039 (H01W1); data restricted"),
}
C_MID, C_LO, C_HI = 1.482, 1.475, 1.490   # km/s SOFAR group speed (E06 convention)
def gc_path(a, b, step_km=5.0):
    la1, lo1, la2, lo2 = map(math.radians, (a[0], a[1], b[0], b[1]))
    p1 = np.array([math.cos(la1)*math.cos(lo1), math.cos(la1)*math.sin(lo1), math.sin(la1)])
    p2 = np.array([math.cos(la2)*math.cos(lo2), math.cos(la2)*math.sin(lo2), math.sin(la2)])
    w = math.acos(float(np.clip(p1 @ p2, -1, 1))); R = 6371.0*w; n = max(int(R/step_km), 2) + 1
    s = np.linspace(0, 1, n)[:, None]; P = (np.sin((1-s)*w)*p1 + np.sin(s*w)*p2)/math.sin(w)
    return np.degrees(np.arcsin(P[:, 2])), np.degrees(np.arctan2(P[:, 1], P[:, 0])), np.linspace(0, R, n)
def gc_km(a, b): return gc_path(a, b, 1e9)[2][-1]
def azimuth(a, b):
    la1, lo1, la2, lo2 = map(math.radians, (a[0], a[1], b[0], b[1]))
    y = math.sin(lo2-lo1)*math.cos(la2); x = math.cos(la1)*math.sin(la2) - math.sin(la1)*math.cos(la2)*math.cos(lo2-lo1)
    return (math.degrees(math.atan2(y, x)) + 360) % 360
_B = None
def bathy():
    global _B
    if _B is None:
        d = np.load(f"{CACHE}/bathy_z5.npz"); _B = (d["lat"], d["lon"], d["z"])
    return _B
def depth_along(la, lo):
    lat, lon, z = bathy()
    iy = np.clip(np.round((lat[0] - la)/0.04).astype(int), 0, len(lat)-1); ix = np.clip(np.round((lo - lon[0])/0.04).astype(int), 0, len(lon)-1)
    return z[iy, ix]
def sofar_axis(lat):
    """Climatological SOFAR-axis depth (m), coarse: ~1100 m equatorward of 40 S (Indian Ocean mid-latitudes, cf. OHASISBIO
    moorings at 980-1290 m), shoaling to ~200 m at 55 S and ~50 m (polar surface duct) south of 60 S. ESTIMATE."""
    a = abs(np.asarray(lat, float))
    return np.interp(a, [0, 40, 48, 55, 60, 90], [1100, 1100, 700, 200, 50, 50])
def hms(t):
    t = t % 86400; return "%02d:%02d:%02d" % (t//3600, (t % 3600)//60, t % 60)
def T(s):  # 'HH:MM:SS' on 8 Mar -> seconds of day
    h, m, x = map(float, s.split(":")); return h*3600 + m*60 + x
