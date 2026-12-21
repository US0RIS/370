"""Observed upper-air humidity (TEMP significant levels, GDAS adpupa dumps) at Cocos (96996), Learmonth (94302) and Perth (94610),
7 Mar 12Z and 8 Mar 00Z 2014: ice saturation ratio at 300-180 hPa (contrail persistence needs RHi >= 100 %) and the
Schmidt-Appleman threshold (Schumann 1996, eta = 0.32). Dew points are w.r.t. water (WMO). RS92-era sondes are dry-biased
at < -40 C by up to ~10-20 % RH (caveat)."""
import subprocess, re, sys, numpy as np, os, json, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/../../..")
DEBUFR = sys.argv[1] if len(sys.argv) > 1 else "/tmp/claude-0/s/899959728276/scratchpad/bufr/bin/debufr"
def ew(T): return np.exp(54.842763 - 6763.22/T - 4.21*np.log(T) + 0.000367*T + np.tanh(0.0415*(T-218.8))*(53.878 - 1331.22/T - 9.44523*np.log(T) + 0.014025*T))  # Murphy-Koop, Pa
def ei(T): return np.exp(9.550426 - 5723.265/T + 3.53068*np.log(T) - 0.00728332*T)
def sac_tcrit(p, eta=0.32, EI=1.25, Q=43.2e6, cp=1004., eps=0.622):
    G = EI*cp*p/(eps*Q*(1-eta)); return -46.46 + 9.43*np.log(G - 0.053) + 0.72*np.log(G - 0.053)**2 + 273.15   # K, RH_w=0 threshold (Schumann 1996)
out = {}
for f in ["gdas.20140307.t12z.adpupa.bufr_d.nr", "gdas.20140308.t00z.adpupa.bufr_d.nr"]:
    tmp = tempfile.NamedTemporaryFile(delete=False).name
    subprocess.run([DEBUFR, "-o", tmp, f"{ROOT}/data/cache/gdas/{f}"], check=True, stdout=subprocess.DEVNULL)
    txt = open(tmp, errors="replace").read().split("MESSAGE TYPE"); os.unlink(tmp)
    for blk in txt:
        m = re.search(r"RPID\s+(96996|94302|94610)\s", blk)
        if not m: continue
        levs, cur = [], None
        for line in blk.split("\n"):
            mm = re.match(r"^\d{6}\s+(PRLC|TMDB|TMDP)\s+(\S+)", line)
            if not mm: continue
            k, v = mm.groups()
            if k == "PRLC": cur = {"p": v}; levs.append(cur)
            elif cur is not None and k not in cur: cur[k] = v
        lev = []
        for L in levs:
            p, t, td = L.get("p"), L.get("TMDB"), L.get("TMDP")
            if None in (p, t, td) or "MISSING" in (p, t, td): continue
            p, t, td = float(p), float(t), float(td)
            if not (18000 <= p <= 30000): continue
            rhi = 100*ew(td)/ei(t)
            lev.append(dict(p_hPa=p/100, T_C=round(t-273.15, 1), RHw=round(float(100*ew(td)/ew(t)), 1), RHi=round(float(rhi), 1),
                            T_SAC_C=round(float(sac_tcrit(p)-273.15), 1)))
        lev = sorted({x["p_hPa"]: x for x in lev}.values(), key=lambda x: -x["p_hPa"])
        key = f"{m.group(1)}_{f[5:18]}"
        if lev and (key not in out or len(lev) > len(out[key])): out[key] = lev
json.dump(out, open(f"{HERE}/radiosondes_uppertrop.json", "w"), indent=1)
for k, v in out.items():
    print(k); [print("   ", x) for x in v]
