"""Schmidt-Appleman contrail formation + persistence (ice supersaturation) from ERA5.

Schumann (1996) formulation. ERA5 'r' is relative humidity w.r.t. ice for T < -23 C (ECMWF mixed-phase
convention), w.r.t. water for T > 0 C, blended between. We convert to RH_water and RH_ice explicitly.
"""
import numpy as np

EI_H2O = 1.25        # kg water / kg fuel
Q_FUEL = 43.2e6      # J/kg
CP = 1004.0
EPS = 0.622


def e_sat_water(T):  # Pa, Sonntag 1994
    return 100 * np.exp(-6096.9385 / T + 16.635794 - 2.711193e-2 * T + 1.673952e-5 * T**2 + 2.433502 * np.log(T))


def e_sat_ice(T):    # Pa, Sonntag 1994
    return 100 * np.exp(-6024.5282 / T + 24.7219 + 1.0613868e-2 * T - 1.3198825e-5 * T**2 - 0.49382577 * np.log(T))


def era5_rh_to_vapour(r_pct, T):
    """ECMWF mixed-phase saturation: alpha=1 water above 0C, 0 (ice) below -23C, quadratic blend."""
    Tc = T - 273.16
    alpha = np.clip((Tc + 23) / 23.0, 0, 1) ** 2
    es = alpha * e_sat_water(T) + (1 - alpha) * e_sat_ice(T)
    return r_pct / 100.0 * es


def sac_threshold(p_pa, eta=0.32):
    """Return (G, T_LM) — slope of mixing line (Pa/K) and threshold temperature for RHw=100% (K)."""
    G = EI_H2O * CP * p_pa / (EPS * Q_FUEL * (1 - eta))
    # T_LM: tangent point where d e_sat_water/dT = G (Schumann 1996 approximation)
    lnG = np.log(G - 0.053)
    T_LM = 273.15 - 46.46 + 9.43 * lnG + 0.72 * lnG**2
    return G, T_LM


def contrail_flags(T, r_pct, p_pa, eta=0.32):
    """Returns (forms, persistent, rhi) arrays. forms: SAC satisfied; persistent: forms & RHi>=100%."""
    e = era5_rh_to_vapour(r_pct, T)
    G, T_LM = sac_threshold(p_pa, eta)
    # contrail forms if the mixing line from ambient (T,e) intersects water saturation:
    # condition: e >= e_sat_water(T_LM) - G*(T_LM - T)  and  T < T_LM
    forms = (T < T_LM) & (e >= e_sat_water(T_LM) - G * (T_LM - T))
    rhi = e / e_sat_ice(T) * 100
    return forms, forms & (rhi >= 100), rhi
