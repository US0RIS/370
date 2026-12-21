"""Format detection and dispatch. `load(paths)` returns a list of Scenes."""
from __future__ import annotations

import os

from . import eog, native, ncdf
from .native import NativeFormatError


def sniff(path):
    b = os.path.basename(path).lower()
    if eog.is_eog(path):
        return "eog"
    if b.endswith((".nc", ".nc4", ".hdf", ".h5", ".he5", ".hdf5", ".cdf")) and not b.endswith(".cdf"):
        return "netcdf"
    if b.endswith(".tif") or b.endswith(".tiff"):
        return "geotiff"
    try:
        with open(path, "rb") as f:
            h = f.read(8)
        if h[:4] == b"\x89HDF" or h[:3] == b"CDF":
            return "netcdf"
    except OSError:
        pass
    return "native"


def load(paths, bbox=None, ephem=None, sat=None):
    """Load every input. EOG layer files are grouped by orbit. Returns (scenes, errors)."""
    scenes, errors = [], []
    eog_files = [p for p in paths if sniff(p) == "eog"]
    for pre, layers in eog.group(eog_files).items():
        try:
            scenes.append(eog.read(layers, bbox=bbox, ephem=ephem))
        except Exception as e:
            errors.append((pre, f"EOG read failed: {e!r}"))
    for p in paths:
        k = sniff(p)
        if k == "eog":
            continue
        try:
            if k == "netcdf":
                scenes.append(ncdf.read(p, sat=sat))
            elif k == "geotiff":
                errors.append((p, "GeoTIFF without the EOG naming pattern: rename to the "
                                  "F{ss}{YYYYMMDDHHMM}.night.OIS.<layer>.co.tif convention or add a reader"))
            else:
                scenes.append(native.decode(p, sat=sat))
        except NativeFormatError as e:
            errors.append((p, f"native OLS decode failed: {e}"))
        except Exception as e:
            errors.append((p, f"{k} read failed: {e!r}"))
    return scenes, errors
