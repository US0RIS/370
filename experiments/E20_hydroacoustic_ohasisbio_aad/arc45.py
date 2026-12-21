"""7th arc, southern end (~43.4 S) to 20 S (BTO 18,400 us at 00:19:37, sea level) with the project's E01 BTO model; same method as E06 arc.py,
extended to its southern end. Cached to arc_7th_45.csv."""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + "/../..")
def arc():
    fn = f"{HERE}/arc_7th_45.csv"
    if os.path.exists(fn): return np.loadtxt(fn, delimiter=",", skiprows=1)
    sys.path.insert(0, ROOT + "/src"); cwd = os.getcwd(); os.chdir(ROOT)
    from satcom import bto_model, geodetic_to_ecef
    from data_io import load_atsb_ephemeris
    eph = load_atsb_ephemeris(); t = 86400 + 19*60 + 37; out = []
    # eastern branch only: the arc's southernmost point is near 43.4 S (BTO min > 18,400 us further south), west of which
    # it curves back north. Scan from the east and take the first crossing.
    for la in np.arange(-45, -19.99, 0.25):
        lo = np.linspace(115, 60, 55001); b = bto_model(t, geodetic_to_ecef(np.full_like(lo, la), lo, 0.0), eph, -495679.0)
        s = np.sign(b - 18400); c = np.where(s[:-1] != s[1:])[0]
        if len(c) == 0: continue
        k = c[0]; k = k if abs(b[k]-18400) < abs(b[k+1]-18400) else k+1
        assert abs(b[k] - 18400) < 5, la; out.append((la, lo[k]))
    os.chdir(cwd); a = np.array(out); np.savetxt(fn, a, delimiter=",", header="lat,lon", comments="", fmt="%.4f"); return a
if __name__ == "__main__":
    a = arc(); print(a[::4])
    e06 = np.loadtxt(f"{ROOT}/experiments/E06_imos_hydroacoustics/arc_7th.csv", delimiter=",", skiprows=1)
    m = {round(r[0], 2): r[1] for r in e06}; d = [abs(m[round(la, 2)] - lo) for la, lo in a if round(la, 2) in m]
    print("max |lon diff| vs E06 arc over common lats: %.4f deg" % max(d))
