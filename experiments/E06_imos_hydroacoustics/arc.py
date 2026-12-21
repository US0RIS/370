"""7th arc (BTO 18,400 us at 00:19:37, sea level) using the project's E01 BTO model (src/satcom.py); cached to arc_7th.csv."""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + "/../..")
def arc():
    fn = f"{HERE}/arc_7th.csv"
    if os.path.exists(fn): return np.loadtxt(fn, delimiter=",", skiprows=1)
    sys.path.insert(0, ROOT + "/src"); os.chdir(ROOT)
    from satcom import bto_model, geodetic_to_ecef
    from data_io import load_atsb_ephemeris
    eph = load_atsb_ephemeris()
    t = 86400 + 19*60 + 37
    lats = np.arange(-41, -19.99, 0.25); out = []
    for la in lats:
        lo = np.linspace(80, 115, 35001); b = bto_model(t, geodetic_to_ecef(np.full_like(lo, la), lo, 0.0), eph, -495679.0)
        k = np.argmin(abs(b - 18400)); assert abs(b[k] - 18400) < 5 and 0 < k < len(lo)-1; out.append((la, lo[k]))
    a = np.array(out); np.savetxt(fn, a, delimiter=",", header="lat,lon", comments="", fmt="%.4f"); return a
if __name__ == "__main__":
    a = arc(); print(a[::8])
