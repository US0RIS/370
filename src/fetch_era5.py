"""Fetch an ERA5 regional subset (NSF-NCAR ds633.0 mirror on AWS, public, no auth).
Source: s3://nsf-ncar-era5/e5.oper.an.pl/  (hourly, 0.25 deg, 37 pressure levels)
Output: data/cache/era5_<var>_<YYYYMMDD>.nc  (region 50S-25N, 55E-125E, levels 100-1000 hPa)
"""
import sys, fsspec, h5py, numpy as np, xarray as xr, os, time
BASE = "https://nsf-ncar-era5.s3.amazonaws.com/e5.oper.an.pl/{ym}/e5.oper.an.pl.{code}.{grid}.{d}00_{d}23.nc"
VARS = {"u": ("128_131_u", "ll025uv", "U"), "v": ("128_132_v", "ll025uv", "V"),
        "t": ("128_130_t", "ll025sc", "T"), "r": ("128_157_r", "ll025sc", "R"),
        "q": ("128_133_q", "ll025sc", "Q"), "z": ("128_129_z", "ll025sc", "Z"),
        "w": ("128_135_w", "ll025sc", "W"), "cc": ("128_248_cc", "ll025sc", "CC"),
        "ciwc": ("128_247_ciwc", "ll025sc", "CIWC")}
LAT = (25.0, -50.0); LON = (55.0, 125.0)

def fetch(var, day, hours):
    code, grid, name = VARS[var]
    out = f"data/cache/era5_{var}_{day}.nc"
    if os.path.exists(out): return out
    url = BASE.format(ym=day[:6], code=code, grid=grid, d=day)
    with fsspec.open(url, "rb", block_size=2**22) as f:
        h = h5py.File(f, "r")
        lat = h["latitude"][:]; lon = h["longitude"][:]; lev = h["level"][:]
        iy = np.where((lat <= LAT[0]) & (lat >= LAT[1]))[0]; ix = np.where((lon >= LON[0]) & (lon <= LON[1]))[0]
        il = np.where(lev >= 100)[0]
        arr = np.empty((len(hours), len(il), len(iy), len(ix)), np.float32)
        for k, hr in enumerate(hours):
            t0 = time.time()
            arr[k] = h[name][hr, il[0]:il[-1]+1, iy[0]:iy[-1]+1, ix[0]:ix[-1]+1]
            print(var, day, hr, f"{time.time()-t0:.1f}s", flush=True)
    times = np.array([np.datetime64(f"{day[:4]}-{day[4:6]}-{day[6:]}T{h:02d}:00") for h in hours])
    ds = xr.Dataset({var: (("time", "level", "latitude", "longitude"), arr)},
                    coords=dict(time=times, level=lev[il], latitude=lat[iy], longitude=lon[ix]))
    ds.attrs["source"] = url
    ds.to_netcdf(out, encoding={var: {"zlib": True, "complevel": 4}})
    return out

if __name__ == "__main__":
    vars_ = sys.argv[1].split(",")
    for var in vars_:
        fetch(var, "20140307", list(range(15, 24)))
        fetch(var, "20140308", [0, 1, 2])
