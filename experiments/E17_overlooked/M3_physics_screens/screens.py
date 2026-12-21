"""Order-of-magnitude screens for channels whose data are not reachable here (DART bottom pressure, GNSS TEC) and for
island instruments vs the posterior (distance). All numbers are ESTIMATES; assumptions are stated inline."""
import math, json
M, v = 1.74e5, 200.0                      # end-of-flight mass (kg, ~ZFW) and impact speed (m/s), catalog defaults
KE = 0.5*M*v**2                           # J
out = {"impact_KE_J": KE, "impact_KE_t_TNT": KE/4.184e9}
# --- DART: pressure at 4-5 km depth from impact-generated surface waves
# Generated wavelengths ~ cavity scale (L ~ 10-50 m); bottom pressure of a deep-water wave decays as exp(-k h).
for L in (50.0, 500.0, 5000.0):
    k = 2*math.pi/L; h = 4500.0
    out[f"dart_bottom_attenuation_L{int(L)}m"] = math.exp(-k*h) if k*h < 700 else 0.0
# Upper bound on a long-wave amplitude by naive energy scaling to the 2004 tsunami (~1e15 J, ~0.5 m at DART ranges),
# ignoring dispersion (which makes it far smaller): eta ~ 0.5 m * sqrt(f*KE/1e15), f = fraction into waves (<= 0.1)
out["dart_eta_upper_bound_m"] = 0.5*math.sqrt(0.1*KE/1e15)
out["dart_noise_floor_m_typical"] = 1e-3   # after tide removal, order of mm (published DART performance, from memory)
# DART standard mode reports 15-min averages unless triggered (threshold ~30 mm); 15-s data only in event mode.
# --- GNSS TEC: compare to Beirut 4 Aug 2020 (~0.5-1.1 kt TNT surface explosion in air; TEC perturbations ~0.1-0.3 TECU reported)
f_air = 0.01                              # fraction of impact KE radiated into the atmosphere as acoustic energy (water impact) - estimate
E_air = KE*f_air
beirut = 1.1*4.184e12
ratio = E_air/beirut
out.update(E_air_J=E_air, ratio_to_beirut=ratio, tec_scaled_TECU_linear=0.3*ratio, tec_scaled_TECU_sqrt=0.3*math.sqrt(ratio), tec_noise_TECU=0.02)
# geometry: an ionospheric piercing point at 300 km for elevation >= 15 deg lies within ~1,000 km of the receiver; the nearest
# GNSS receivers (Cocos, Christmas, Perth/Albany region) are 1,500-2,600 km from the southern 7th arc (E17 proximity).
json.dump(out, open(__file__.replace("screens.py", "screens.json"), "w"), indent=1)
for k, x in out.items(): print(f"{k:40s} {x:.3g}")
