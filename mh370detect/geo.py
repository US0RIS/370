"""Geodesy helpers (WGS84) and land-distance test."""
import json
import numpy as np
from pathlib import Path

A = 6378137.0
F = 1 / 298.257223563
B = A * (1 - F)
E2 = F * (2 - F)
R_EARTH_KM = 6371.0088


def lla2ecef(lat, lon, h=0.0):
    lat, lon = np.radians(lat), np.radians(lon)
    n = A / np.sqrt(1 - E2 * np.sin(lat) ** 2)
    return np.stack([(n + h) * np.cos(lat) * np.cos(lon), (n + h) * np.cos(lat) * np.sin(lon),
                     (n * (1 - E2) + h) * np.sin(lat)], axis=-1)


def ecef2lla(xyz):
    x, y, z = xyz[..., 0], xyz[..., 1], xyz[..., 2]
    lon = np.arctan2(y, x)
    p = np.hypot(x, y)
    lat = np.arctan2(z, p * (1 - E2))
    for _ in range(5):
        n = A / np.sqrt(1 - E2 * np.sin(lat) ** 2)
        h = p / np.cos(lat) - n
        lat = np.arctan2(z, p * (1 - E2 * n / (n + h)))
    return np.degrees(lat), np.degrees(lon), h


def gc_dist_km(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dl = np.radians(np.asarray(lon2) - np.asarray(lon1))
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * R_EARTH_KM * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def gc_dest(lat, lon, brg_deg, d_km):
    p1, l1, b = np.radians(lat), np.radians(lon), np.radians(brg_deg)
    dr = np.asarray(d_km) / R_EARTH_KM
    p2 = np.arcsin(np.sin(p1) * np.cos(dr) + np.cos(p1) * np.sin(dr) * np.cos(b))
    l2 = l1 + np.arctan2(np.sin(b) * np.sin(dr) * np.cos(p1), np.cos(dr) - np.sin(p1) * np.sin(p2))
    return np.degrees(p2), (np.degrees(l2) + 540) % 360 - 180


def gc_bearing(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dl = np.radians(np.asarray(lon2) - np.asarray(lon1))
    return (np.degrees(np.arctan2(np.sin(dl) * np.cos(p2), np.cos(p1) * np.sin(p2) - np.sin(p1) * np.cos(p2) * np.cos(dl))) + 360) % 360


def apparent_ground_point(sat_ecef, lat, lon, h_m):
    """Where a satellite sensor geolocating to the WGS84 ellipsoid maps an object at (lat, lon, h):
    intersection of the ray satellite->object, continued beyond the object, with the ellipsoid.
    Exact line-of-sight model; to first order a shift of h*tan(VZA) away from the satellite."""
    S = np.asarray(sat_ecef, float)
    P = lla2ecef(lat, lon, h_m)
    d = P - S
    w = np.array([1 / A ** 2, 1 / A ** 2, 1 / B ** 2])
    a = (d * d * w).sum(-1)
    b = 2 * (S * d * w).sum(-1)
    c = (S * S * w).sum(-1) - 1
    t = (-b - np.sqrt(b * b - 4 * a * c)) / (2 * a)   # first intersection along the ray from the satellite
    G = S + t[..., None] * d if np.ndim(t) else S + t * d
    la, lo, _ = ecef2lla(G)
    return la, lo


class LandDistance:
    """Is a point at least `km` from Natural Earth 10 m land + minor islands? (shapely STRtree)."""

    def __init__(self, files=None):
        from shapely.geometry import shape
        from shapely import STRtree
        repo = Path(__file__).resolve().parents[1]
        files = files or [repo / 'data/cache/ne/ne_10m_land.geojson', repo / 'data/cache/ne/ne_10m_minor_islands.geojson']
        geoms = []
        for f in files:
            for ft in json.load(open(f))['features']:
                g = shape(ft['geometry'])
                geoms.extend(list(g.geoms) if hasattr(g, 'geoms') else [g])
        self.geoms = geoms
        self.tree = STRtree(geoms)

    def far_from_land(self, lat, lon, km):
        """Vectorised: True where no land lies within ~km (ellipse in degrees; conservative x1.05)."""
        from shapely import points
        lat = np.atleast_1d(lat).astype(float); lon = np.atleast_1d(lon).astype(float)
        out = np.ones(lat.shape, bool)
        dlat = km * 1.05 / 111.2
        for i, (la, lo) in enumerate(zip(lat, lon)):
            dlon = min(km * 1.05 / (111.2 * max(np.cos(np.radians(la)), 0.05)), 179)
            from shapely.geometry import box
            bb = box(lo - dlon, la - dlat, lo + dlon, la + dlat)
            cand = self.tree.query(bb)
            if len(cand) == 0:
                continue
            # precise check: geodesic distance to nearest vertex-ish via projected local metric
            p = points(lo, la)
            for j in cand:
                g = self.geoms[j]
                if not g.intersects(bb):
                    continue
                # local equirectangular distance
                from shapely.ops import nearest_points
                q = nearest_points(g, p)[0]
                if gc_dist_km(la, lo, q.y, q.x) < km:
                    out[i] = False
                    break
        return out
