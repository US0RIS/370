"""De-duplication of equivalent trajectories by distance in state-history space.

Two trajectories are "equivalent" when their position histories on a common time grid are close:
    d(a, b) = sqrt( mean_t [ gc_dist(a_t, b_t)^2 + (alt_scale * (alt_a,t - alt_b,t))^2 ] )   (metres)
Greedy leader clustering in order of decreasing weight (or score): a trajectory joins the first leader within
`threshold_m`; leaders keep the summed weight of their members. Different leg programs that fly the same path (e.g. a
CTT leg vs an LNAV leg at low latitude, or an event whose value equals the current value) collapse to one entry.
"""
from __future__ import annotations
import numpy as np

R_E = 6371000.0


def _gc(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2); dl = np.radians(lon2 - lon1)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * R_E * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def history_distance(lat_a, lon_a, alt_a, lat_b, lon_b, alt_b, alt_scale=1.0):
    """lat/lon/alt: (T,) arrays for a, (T, M) for b -> (M,) RMS distance in metres."""
    d = _gc(lat_a[:, None], lon_a[:, None], lat_b, lon_b)
    dz = alt_scale * (alt_a[:, None] - alt_b)
    return np.sqrt(np.nanmean(d * d + dz * dz, axis=0))


def dedup(lat, lon, alt, weight=None, threshold_m=5000.0, alt_scale=1.0, max_leaders=None):
    """lat, lon, alt: (T, M). Returns dict(leaders: indices, member_of: (M,) leader index, leader_weight)."""
    T, M = lat.shape
    w = np.ones(M) if weight is None else np.asarray(weight, float)
    order = np.argsort(-w, kind='stable')
    member = np.full(M, -1)
    leaders = []
    for i in order:
        if member[i] >= 0: continue
        leaders.append(i); member[i] = i
        rest = np.flatnonzero(member < 0)
        if len(rest) == 0: break
        d = history_distance(lat[:, i], lon[:, i], alt[:, i], lat[:, rest], lon[:, rest], alt[:, rest], alt_scale)
        member[rest[d <= threshold_m]] = i
        if max_leaders and len(leaders) >= max_leaders:
            rem = np.flatnonzero(member < 0)
            if len(rem):  # assign remaining to nearest leader
                L = np.array(leaders)
                dd = np.stack([history_distance(lat[:, l], lon[:, l], alt[:, l], lat[:, rem], lon[:, rem], alt[:, rem], alt_scale) for l in L])
                member[rem] = L[np.argmin(dd, 0)]
            break
    leaders = np.array(leaders, int)
    lw = np.array([w[member == l].sum() for l in leaders])
    return {'leaders': leaders, 'member_of': member, 'leader_weight': lw}
