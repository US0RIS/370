"""Small spherical-geometry helpers for building display layers (not used for inference)."""
from __future__ import annotations
import math

R_EARTH = 6371008.8


def destination(lat: float, lon: float, brg_deg: float, dist_m: float) -> tuple[float, float]:
    p1, l1, b, d = math.radians(lat), math.radians(lon), math.radians(brg_deg), dist_m / R_EARTH
    p2 = math.asin(math.sin(p1) * math.cos(d) + math.cos(p1) * math.sin(d) * math.cos(b))
    l2 = l1 + math.atan2(math.sin(b) * math.sin(d) * math.cos(p1), math.cos(d) - math.sin(p1) * math.sin(p2))
    return math.degrees(p2), (math.degrees(l2) + 540) % 360 - 180


def haversine(lat1, lon1, lat2, lon2) -> float:
    p1, p2 = math.radians(lat1), math.radians(lat2)
    a = math.sin((p2 - p1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(math.radians(lon2 - lon1) / 2) ** 2
    return 2 * R_EARTH * math.asin(math.sqrt(min(1.0, a)))


def circle(lat: float, lon: float, radius_m: float, n: int = 72) -> dict:
    ring = [list(reversed(destination(lat, lon, 360.0 * i / n, radius_m))) for i in range(n)]
    ring.append(ring[0])
    return {'type': 'Polygon', 'coordinates': [[[round(x, 5), round(y, 5)] for x, y in ring]]}


def ellipse(lat: float, lon: float, a_m: float, b_m: float, rot_deg: float, n: int = 72) -> dict:
    """Ellipse with semi-axis a along bearing rot_deg and b perpendicular."""
    ring = []
    for i in range(n):
        th = 2 * math.pi * i / n
        x, y = a_m * math.cos(th), b_m * math.sin(th)
        d = math.hypot(x, y)
        brg = rot_deg + math.degrees(math.atan2(y, x))
        la, lo = destination(lat, lon, brg, d)
        ring.append([round(lo, 5), round(la, 5)])
    ring.append(ring[0])
    return {'type': 'Polygon', 'coordinates': [ring]}


def buffer_segment(p0: tuple[float, float], p1: tuple[float, float], r_m: float, n: int = 24) -> dict:
    """Stadium (capsule) polygon around the segment p0-p1 (lon, lat), radius r_m."""
    (lo0, la0), (lo1, la1) = p0, p1
    y = math.sin(math.radians(lo1 - lo0)) * math.cos(math.radians(la1))
    x = math.cos(math.radians(la0)) * math.sin(math.radians(la1)) - \
        math.sin(math.radians(la0)) * math.cos(math.radians(la1)) * math.cos(math.radians(lo1 - lo0))
    brg = math.degrees(math.atan2(y, x))
    ring = []
    for i in range(n + 1):  # cap around p1
        la, lo = destination(la1, lo1, brg - 90 + 180.0 * i / n, r_m)
        ring.append([round(lo, 5), round(la, 5)])
    for i in range(n + 1):  # cap around p0
        la, lo = destination(la0, lo0, brg + 90 + 180.0 * i / n, r_m)
        ring.append([round(lo, 5), round(la, 5)])
    ring.append(ring[0])
    return {'type': 'Polygon', 'coordinates': [ring]}


def feature(geom: dict, **props) -> dict:
    return {'type': 'Feature', 'geometry': geom, 'properties': props}


def fc(features: list, **props) -> dict:
    d = {'type': 'FeatureCollection', 'features': features}
    if props:
        d['properties'] = props
    return d
