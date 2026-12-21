"""Calibrated per-file features for Portland 3274 (identical feature definition to E06 features.py)."""
import os, glob, numpy as np
from multiprocessing import Pool
from p_common import *
import features as F   # E06 module
def process(path):
    o = f"{FEAT}/{os.path.basename(path)[:-4]}.npz"
    if os.path.exists(o): return o
    r = R.read_dat(path); p = R.to_pressure(r["volts"], r["fs"], "3274", CALDIR)
    feat = F.features_from_pressure(p, r["fs"]); utc = R.utc_from_clock("3274", r["clock_start"])
    np.savez_compressed(o, utc_start=utc, fs=r["fs"], nsamp=r["nsamp"], overload=r["overload"], src=path.replace(CACHE, ""), counts_min=0, **feat)
    return o
if __name__ == "__main__":
    os.makedirs(FEAT, exist_ok=True); fs = sorted(glob.glob(f"{RAW}/*.DAT")); print(len(fs))
    with Pool(6) as pool: n = sum(1 for _ in pool.imap_unordered(process, fs, chunksize=4))
    print("done", n)
