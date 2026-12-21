"""CLI.

  python -m mh370ols process <files...> --out <dir> [options]   run the pre-registered pipeline
  python -m mh370ols inspect <file>                            decode and print the header / layout diagnostics
"""
import argparse
import json
import sys

import numpy as np


def main(argv=None):
    ap = argparse.ArgumentParser(prog="mh370ols")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("process")
    p.add_argument("files", nargs="+", help="native NCEI OLS orbit files, EOG GeoTIFF layers, or netCDF/HDF")
    p.add_argument("--out", required=True)
    p.add_argument("--ephem", default=None, help="SSJ CDF (default: data/cache/dmsp_eph/f<sat>[_YYYYMMDD].cdf)")
    p.add_argument("--ensemble", default="e02", help="'e02' (FREEZE default), path to generic ensemble npz, or 'none'")
    p.add_argument("--bbox", nargs=4, type=float, default=None, help="lon0 lat0 lon1 lat1 window for gridded inputs")
    p.add_argument("--n-null", type=int, default=1000)
    p.add_argument("--n-random", type=int, default=10000)
    p.add_argument("--n-inj", type=int, default=200)
    p.add_argument("--test", action="store_true", help="label all outputs TEST (FREEZE §7)")
    p.add_argument("--root", default=".")
    p.add_argument("--subset", default=None, help="npy of draw indices for an S1-loc test (must be registered in FREEZE.md)")
    q = sub.add_parser("inspect")
    q.add_argument("file")
    a = ap.parse_args(argv)
    if a.cmd == "process":
        from .pipeline import process
        r = process(a.files, a.out, ensemble=None if a.ensemble == "none" else a.ensemble, ephem=a.ephem,
                    bbox=tuple(a.bbox) if a.bbox else None, n_null=a.n_null, n_random=a.n_random, n_inj=a.n_inj,
                    test=a.test, root=a.root, subset=a.subset)
        print(json.dumps({s["tag"]: s.get("S1", {}).get("decision", s.get("S1")) for s in r["scenes"]}, indent=1, default=str))
        if r["errors"]:
            print("ERRORS:", json.dumps(r["errors"], indent=1))
            return 2
        return 0
    if a.cmd == "inspect":
        from .formats import load
        sc, err = load([a.file])
        for s in sc:
            m = {k: v for k, v in s.meta.items()}
            print(json.dumps(m, indent=1, default=str)[:6000])
            print("shape", s.shape, "TB range", np.nanmin(s.tb), np.nanmax(s.tb))
        for e in err:
            print("ERROR", e)
        return 0 if sc else 2


if __name__ == "__main__":
    sys.exit(main())
