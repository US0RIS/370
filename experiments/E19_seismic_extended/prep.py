"""Compute and cache 1-s band power series (both bands) for every station with data, and the travel-time table."""
from e19lib import *
import concurrent.futures as cf
keys = available()
print(len(keys), keys)
def go(k):
    for b in (BAND, BAND_ALT): power_series(k, b)
    return k
with cf.ProcessPoolExecutor(3) as ex:
    for k in ex.map(go, keys): print("ok", k, flush=True)
A, K, R, LF, LEG, TT = geometry_table()
print("tt table", TT.shape)
