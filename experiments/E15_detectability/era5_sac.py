"""Add ERA5 Schmidt-Appleman contrail formation / persistence flags at each aircraft's position and flight level.
ERA5 hourly pressure levels (NSF-NCAR ds633.0 mirror, public S3). Nearest hour; linear interpolation in ln p between
levels at the aircraft's pressure altitude (from baro altitude, ISA); nearest 0.25 deg cell.
Output: out/era5_sac.json  {"<sat>|<date>|<hex>": {T, rh, p_hpa, forms_eta{0.28,0.32,0.38}, persistent, rhi}}"""
import sys, json, glob
from pathlib import Path
import numpy as np, fsspec, h5py
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'src'))
from contrail import contrail_flags

BASE = "https://nsf-ncar-era5.s3.amazonaws.com/e5.oper.an.pl/{ym}/e5.oper.an.pl.{code}.ll025sc.{d}00_{d}23.nc"
CODES = {'T': '128_130_t', 'R': '128_157_r'}
OUT = REPO / 'experiments/E15_detectability/out/era5_sac.json'


def p_isa(h_ft):
    h = h_ft * 0.3048
    return np.where(h < 11000, 101325 * (1 - 2.25577e-5 * h) ** 5.25588, 22632.06 * np.exp(-(h - 11000) / 6341.62))


def main():
    res = json.loads(OUT.read_text()) if OUT.exists() else {}
    rows = []
    for f in sorted([f for f in glob.glob(str(REPO / 'experiments/E15_detectability/out/*.jsonl')) if 'gts2014' not in f]):
        for l in open(f):
            r = json.loads(l)
            if r['kind'] == 'aircraft' or (r['kind'] == 'N2' and r.get('shift_s', 0) > 0):
                k = f"{r['sat']}|{r['date']}|{r['hex']}"
                if k not in res and r['kind'] == 'aircraft':
                    rows.append(r)
    by = {}
    for r in rows:
        hr = int(round((r['t'] % 86400) / 3600.0))
        day = r['date'].replace('-', '')
        if hr == 24:   # next day file; fall back to 23 (<=30 min error)
            hr = 23
        by.setdefault((day, hr), []).append(r)
    files = {}
    for (day, hr), rr in sorted(by.items()):
        slabs = {}
        for v, code in CODES.items():
            key = (day, v)
            if key not in files:
                files[key] = h5py.File(fsspec.open(BASE.format(ym=day[:6], code=code, d=day), 'rb', block_size=2 ** 22).open(), 'r')
            h = files[key]
            lev = h['level'][:]
            il = np.where((lev >= 100) & (lev <= 450))[0]
            slabs[v] = h[v][hr, il[0]:il[-1] + 1, :, :]
            slabs['lev'] = lev[il]; slabs['lat'] = h['latitude'][:]; slabs['lon'] = h['longitude'][:]
        for r in rr:
            p = float(p_isa(r['alt_baro']))
            i = int(np.argmin(np.abs(slabs['lat'] - r['true_lat'])))
            j = int(np.argmin(np.abs(slabs['lon'] - (r['true_lon'] % 360))))
            lp = np.log(slabs['lev'] * 100.0)
            T = float(np.interp(np.log(p), lp, slabs['T'][:, i, j])); R = float(np.interp(np.log(p), lp, slabs['R'][:, i, j]))
            d = dict(T=T, r=R, p_hpa=p / 100, hour=hr)
            for eta in (0.28, 0.32, 0.38):
                fo, pe, rhi = contrail_flags(np.array(T), np.array(R), np.array(p), eta)
                d[f'forms_{eta}'] = bool(fo); d[f'persist_{eta}'] = bool(pe); d['rhi'] = float(rhi)
            res[f"{r['sat']}|{r['date']}|{r['hex']}"] = d
        print(day, hr, len(rr), flush=True)
        OUT.write_text(json.dumps(res))
    OUT.write_text(json.dumps(res))


if __name__ == '__main__':
    main()
