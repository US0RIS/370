"""Order-of-magnitude estimates used in catalog/hypotheses.yaml.

Every number printed here is an ESTIMATE derived from stated assumptions
(not a measurement). Run:  python3 catalog/calc/magnitudes.py
"""
import math

C = 2.998e8; KB = 1.381e-23; H = 6.626e-34; G0 = 9.81
RHO_W = 1025.0; C_W = 1500.0; RHO_A = 1.2
P_REF_W = 1e-6  # 1 uPa


def db(x):
    return 10 * math.log10(x)


def planck(lam_m, T):
    """Spectral radiance W m^-2 sr^-1 m^-1."""
    return 2 * H * C**2 / lam_m**5 / (math.exp(H * C / (lam_m * KB * T)) - 1)


def hdr(s):
    print("\n== " + s)


# ---------------------------------------------------------------- impact
hdr("Impact kinetic energy (mass at fuel exhaustion ~ZFW 1.7e5 kg, est.)")
M = 1.74e5
for v in (70, 150, 200, 250):
    ke = 0.5 * M * v**2
    print(f"v={v:3d} m/s  KE={ke:.2e} J  = {ke/4.184e9:.2f} t TNT")
KE = 0.5 * M * 200**2

hdr("Underwater acoustic source level from impact (acoustic efficiency eta, duration tau)")
for eta in (1e-4, 1e-3, 1e-2):
    for tau in (0.1, 1.0):
        P = eta * KE / tau
        I1 = P / (2 * math.pi)  # half-space radiation at 1 m
        p = math.sqrt(I1 * RHO_W * C_W)
        print(f"eta={eta:.0e} tau={tau:3.1f}s  P_ac={P:.1e} W  SL={20*math.log10(p/P_REF_W):.0f} dB re 1uPa@1m")


def tl_sofar(r_km, r0_km=3.0, coupling_db=0.0, alpha_db_per_km=0.0):
    """Spherical to r0, cylindrical beyond; plus a lumped coupling loss."""
    r = r_km * 1e3; r0 = r0_km * 1e3
    return 20 * math.log10(r0) + 10 * math.log10(r / r0) + coupling_db + alpha_db_per_km * r_km

hdr("Received level at hydrophones (SL 220 dB, coupling loss 20-40 dB for near-surface source)")
for name, r in (("IMOS Perth Canyon/HA01 (~1600-2100 km)", 1900), ("HA08 Diego Garcia (~3000-4000 km)", 3500),
                ("OHASISBIO Amsterdam-Is. mooring (~1300-1800 km, est.)", 1500)):
    for cl in (20, 40):
        rl = 220 - tl_sofar(r, coupling_db=cl)
        print(f"{name:52s} coupling={cl}dB  RL={rl:.0f} dB re 1uPa (broadband 5-100 Hz)")
print("Ambient noise 5-100 Hz in band ~ 95-110 dB re 1uPa (spectrum ~80-90 dB/Hz x ~100 Hz), est.")
print("Travel time 1900 km / 1.485 km/s = %.0f min" % (1900 / 1.485 / 60))

hdr("Implosion energy E = rho g h V for trapped-gas volumes (sinking wreck)")
for V in (0.01, 0.1, 1.0, 10.0):
    row = []
    for h in (100, 500, 1000, 3000):
        row.append(f"h={h}m:{RHO_W*G0*h*V:.1e}J")
    print(f"V={V:5.2f} m3  " + "  ".join(row))
print("Reference scale: a 1 m3 collapse at 1000 m releases ~1e7 J, i.e. ~2.4 kg TNT-equivalent energy;")
print("implosions radiate a large fraction acoustically (bubble-pulse), giving SL ~ 220-240 dB (est.).")
print("Sinking speed of dense wreckage 2-10 m/s -> 1000 m reached in ~2-8 min, 4000 m in ~7-35 min.")

hdr("Infrasound from impact (AFTAC-type scaling P[Pa]=5.95e4*(R_km/sqrt(W_kt))^-1.41)")
W_kt = KE / 4.184e12
for frac in (1.0, 0.01):
    for R in (1000, 2000):
        P = 5.95e4 * (R / math.sqrt(W_kt * frac))**-1.41
        print(f"air-coupled fraction={frac:5.2f} R={R} km  P={P:.1e} Pa  (IMS noise 0.5-2 Hz ~1e-2..1e-1 Pa)")

hdr("Seismic magnitude equivalent of impact (seismic efficiency 1e-4..1e-2)")
for eff in (1e-4, 1e-2):
    Es = eff * KE
    print(f"eff={eff:.0e} Es={Es:.1e} J  M~{(math.log10(Es)-4.8)/1.5:.1f}")

# ---------------------------------------------------------------- optics
hdr("Aircraft lights vs VIIRS DNB (pixel 742 m; spec Lmin 3 nW cm^-2 sr^-1 at SNR>=10 -> noise ~0.3 nW cm^-2 sr^-1, est.)")
lm_per_W = 683.0
for name, cd, eff in (("anti-collision strobe (peak, >=400 cd)", 400, 1.0), ("nav lights total (~100 cd, red/green ~0.2 eff)", 100, 0.2),
                      ("cabin windows (est. 100 W visible escaping, isotropic up ~ 10 cd-eq)", 30, 1.0), ("landing light beam (~3e5 cd) seen off-axis/up ~1%", 3e3, 1.0)):
    I_W_sr = cd / (lm_per_W * eff)
    L = I_W_sr / 742.0**2
    print(f"{name:65s} I={I_W_sr:.2e} W/sr  pixel-avg L={L:.1e} W m^-2 sr^-1 = {L*1e5:.3f} nW cm^-2 sr^-1")
for W in (10.0, 20.0):
    L = W / (2 * math.pi) / 742.0**2
    print(f"total incandescent lighting {W:.0f} W radiated in 500-900 nm over 2pi sr (est.): L={L:.1e} W m^-2 sr^-1 = {L*1e5:.2f} nW cm^-2 sr^-1 -> SNR ~{L*1e5/0.3:.1f}")
print("DNB fishing-boat detections correspond to ~kW-class lamps: L ~ 1e-4..1e-3 W m^-2 sr^-1 per pixel.")
print("Strobe duty cycle ~1e-3 (ms flash, ~1 Hz) further reduces detection probability.")

hdr("Thermal IR: engine hot parts in a 1 km pixel at 3.9 um and 11 um")
for lam in (3.9e-6, 11e-6):
    Bsea = planck(lam, 295.0); Bhot = planck(lam, 700.0); Bair = planck(lam, 230.0)
    f = 6.0 / 1e6  # ~6 m^2 hot nozzle/plume visible from above
    Lmix = (1 - f) * Bsea + f * Bhot
    # brightness temperature change
    def btemp(L):
        return H * C / (lam * KB) / math.log(1 + 2 * H * C**2 / (lam**5 * L))
    dT = btemp(Lmix) - 295.0
    fa = 1500.0 / 1e6
    dTc = btemp((1 - fa) * Bsea + fa * Bair) - 295.0
    print(f"lam={lam*1e6:4.1f} um  hot-spot dTb=+{dT:.3f} K   cold airframe occultation dTb={dTc:.3f} K  (NEdT ~0.05-0.1 K)")

hdr("Schmidt-Appleman contrail threshold (Schumann 1996 approx; EI_H2O=1.23, Q=43.2 MJ/kg)")
for p_hpa in (200, 238, 250, 300):
    for eta in (0.30, 0.35):
        Gp = 1.23 * 1004 * p_hpa * 100 / (0.622 * 43.2e6 * (1 - eta))
        x = math.log(Gp - 0.053)
        Tc = -46.46 + 9.43 * x + 0.720 * x * x
        print(f"p={p_hpa} hPa eta={eta}: G={Gp:.2f} Pa/K  T_crit(RH=0)={Tc:.1f} C (formation needs T below ~this; persistence needs ice supersat.)")

hdr("Spaceborne cloud radars vs aircraft hard target (sigma=30 m^2)")
for name, lam, beam_d, gate, Kw, zmin in (("TRMM PR 13.8 GHz", 0.0217, 5000, 250, 0.93, 17), ("GPM DPR Ku", 0.0220, 5000, 250, 0.93, 13),
                                           ("CloudSat CPR 94 GHz", 0.0032, 1400, 480, 0.75, -30)):
    V = math.pi * (beam_d / 2)**2 * gate
    eta_v = 30.0 / V
    Z = eta_v * lam**4 / (math.pi**5 * Kw) * 1e18
    print(f"{name:22s} Ze={db(Z):6.1f} dBZ vs min detectable {zmin} dBZ")

hdr("Ground C-band weather radar vs aircraft (Pt=250 kW, G=45 dBi, lam=5.3 cm, B=1 MHz, NF=3 dB, sigma=20 m^2)")
for R in (100e3, 200e3, 300e3):
    Pr = 2.5e5 * (10**4.5)**2 * 0.053**2 * 20 / ((4 * math.pi)**3 * R**4)
    N = KB * 290 * 1e6 * 2
    print(f"R={R/1e3:.0f} km  Pr={db(Pr/1e-3):.1f} dBm  SNR={db(Pr/N):.1f} dB (single pulse; radar horizon for FL350 ~ 4.12*sqrt(10700)= {4.12*math.sqrt(10700):.0f} km)")

hdr("Aircraft X-band weather radar emission into a satellite 10.65 GHz radiometer (AMSR2-like)")
eirp_side = 1e3  # W, upward sidelobe, est.
S = eirp_side / (4 * math.pi * (700e3)**2)
Pr = S * 1.2 * 10**(-5)  # Ae~1.2 m^2, 50 dB out-of-band rejection (est.)
duty = 3e-3
print(f"flux={S:.1e} W/m2  in-band after rejection={Pr:.1e} W  dTb~{Pr/(KB*1e8):.2f} K peak, x duty {duty} -> {Pr/(KB*1e8)*duty:.4f} K")

hdr("ELT 406 MHz through seawater: skin depth")
d = 1 / math.sqrt(math.pi * 406e6 * 4 * math.pi * 1e-7 * 4.0)
print(f"skin depth = {d*100:.1f} cm -> 1 m submersion = {8.686/d:.0f} dB/m attenuation")

hdr("NO2 column from engine exhaust vs OMI detection (~1e15 molec/cm2)")
nox_kg_h = 15e-3 * 6500
col = nox_kg_h / 900.0 / (1e3 * 1e4)  # kg per m2 for 10 km wide plume, per km of track at 900 km/h
print(f"NOx {nox_kg_h:.0f} kg/h -> column ~{col/0.046*6.022e23/1e4:.1e} molec/cm2")

hdr("Halon 1301 release (est. <=200 kg) vs global atmospheric burden (~3.3 ppt)")
moles_air = 1.8e20
print(f"global mixing ratio increase = {200/0.149/moles_air*1e12:.1e} ppt")

hdr("Residual fluids slick area (estimates)")
for name, L in (("hydraulic fluid (3 systems, est.)", 200), ("engine oil x2 + IDG/APU (est.)", 70), ("unusable/residual fuel (est.)", 300)):
    for t in (1e-6, 1e-7):
        print(f"{name:38s} {L:4d} L at {t*1e6:.1f} um -> {L*1e-3/t/1e6:7.1f} km2")

hdr("Magnetic dipole of wreck (est. m~1e4 A m^2)")
for r in (50, 4000, 10000):
    print(f"r={r} m  B={1e-7*1e4/r**3*1e9:.2e} nT")

hdr("Probability a given altimeter ground track passes within w/2 of a point (track spacing s)")
for name, s, w, n in (("Jason-2 (10-d repeat, ~250 km spacing at 35S)", 250, 10, 1), ("SARAL (35-d, ~65 km at 35S)", 65, 10, 1)):
    print(f"{name}: per-cycle chance ~ {w/s:.2f} x (fraction of cycle elapsed in slick lifetime)")

hdr("Gravity anomaly of a 1.7e5 kg wreck at 4 km (point mass)")
print(f"dg = {6.674e-11*1.7e5/4000**2*1e5:.1e} mGal at sea surface; GRACE sensitivity ~1 cm EWH at 300 km scale")

hdr("Line-of-sight radio horizon for FL350 aircraft (k=4/3)")
print(f"{4.12*math.sqrt(10700):.0f} km (aircraft-to-ground antenna at sea level)")
