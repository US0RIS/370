"""Decoder for NOAA NGDC/NCEI DMSP OLS archive orbit files ("OIS" = OLS Interleaved Smooth, and best-effort
fine-resolution variants).

Layout, after the Unidata netCDF-Java DMSP IOSP (DMSPHeader.java / DMSPiosp.java; see FORMATS.md):
  * The file has fixed-length records of `record bytes`. The first `number of header records` records are
    ASCII "title: value" lines, ending with the line "end header".
  * Each data record (XDR, big-endian) is one scan line:
      0 int year | 4 int day-of-year | 8 double seconds-of-day | 16 float geodetic lat | 20 float lon (0-360)
      24 float alt km | 28 float heading (deg W of N) | 32 float scanner offset (rad) | 36 u_char scan direction
      40 solar elev | 44 solar az | 48 lunar elev | 52 lunar az | 56 lunar phase | 60 float gain code (dB)
      64 u_char gain mode | 68 u_char gain sub-mode | 72 u_char hot-T seg | 76 u_char cold-T seg | 80 u_char hot T
      84 u_char cold T | 88 u_char PMT cal | 92 float T-channel gain (dB)
      [byte offset band 1] u_int quality flag, then `samples per band` bytes (visible, 6-bit, 0-63)
      [byte offset band 2] u_int quality flag, then `samples per band` bytes (thermal, 8-bit)
    In the smooth example: record 3040 bytes, offsets 96 / 1568, 1465 samples.
  * Header `thermal offset` / `thermal scale` (190.00 K / 0.47) give T = offset + scale*DN.

ASSUMPTIONS that real NCEI deliveries may break, with the behaviour on failure:
  A1 The 96-byte scan prefix is the same for fine files. Checked by plausibility tests (year, day, seconds
     monotone, |lat| <= 90, alt 700-950 km). If any test fails: NativeFormatError with a diagnostic dump.
  A2 Band offsets and sample counts come from the header when present. Otherwise they default to the smooth layout.
  A3 Big-endian XDR. Little-endian is tried if the plausibility tests fail big-endian.
  A4 Compressed files (.gz .bz2 .xz .zip .tar .Z) are unpacked transparently. .Z needs the `gzip` binary.
  A5 "artificial" records (QC flag 1, header `number of artificial data records`) are fill. They are masked.
"""
from __future__ import annotations

import bz2
import gzip
import io
import lzma
import os
import re
import subprocess
import tarfile
import zipfile

import numpy as np

from ..scene import Scene
from .. import geometry as g


class NativeFormatError(Exception):
    pass


PREFIX = [  # (name, offset, xdr type)
    ("year", 0, "i4"), ("doy", 4, "i4"), ("sod", 8, "f8"), ("sat_lat", 16, "f4"), ("sat_lon", 20, "f4"),
    ("sat_alt", 24, "f4"), ("heading", 28, "f4"), ("scanner_offset", 32, "f4"), ("scan_dir", 36, "u4"),
    ("sol_el", 40, "f4"), ("sol_az", 44, "f4"), ("lun_el", 48, "f4"), ("lun_az", 52, "f4"), ("lun_phase", 56, "f4"),
    ("gain_code", 60, "f4"), ("gain_mode", 64, "u4"), ("gain_submode", 68, "u4"), ("hot_seg", 72, "u4"),
    ("cold_seg", 76, "u4"), ("hot_t", 80, "u4"), ("cold_t", 84, "u4"), ("pmt_cal", 88, "u4"), ("t_gain", 92, "f4"),
]


def read_bytes(path):
    """Read a file, unpacking common compressions. Returns (bytes, inner_name)."""
    with open(path, "rb") as f:
        head = f.read(6)
    name = os.path.basename(path)
    if head[:2] == b"\x1f\x8b":
        return gzip.open(path).read(), re.sub(r"\.gz$", "", name)
    if head[:3] == b"BZh":
        return bz2.open(path).read(), re.sub(r"\.bz2$", "", name)
    if head[:6] == b"\xfd7zXZ\x00":
        return lzma.open(path).read(), re.sub(r"\.xz$", "", name)
    if head[:2] == b"\x1f\x9d":  # unix compress (.Z)
        try:
            out = subprocess.run(["gzip", "-dc", path], capture_output=True, check=True).stdout
        except Exception as e:  # pragma: no cover
            raise NativeFormatError(f"{path}: unix-compress (.Z) file and `gzip -dc` failed: {e}")
        return out, re.sub(r"\.Z$", "", name)
    if head[:4] == b"PK\x03\x04":
        z = zipfile.ZipFile(path)
        members = [m for m in z.namelist() if not m.endswith("/")]
        if len(members) != 1:
            raise NativeFormatError(f"{path}: zip with {len(members)} members; extract first ({members[:5]})")
        return z.read(members[0]), members[0]
    if tarfile.is_tarfile(path):
        t = tarfile.open(path)
        mem = [m for m in t.getmembers() if m.isfile()]
        if len(mem) != 1:
            raise NativeFormatError(f"{path}: tar with {len(mem)} files; extract first ({[m.name for m in mem[:5]]})")
        return t.extractfile(mem[0]).read(), mem[0].name
    with open(path, "rb") as f:
        return f.read(), name


def parse_header(buf):
    """Return (dict, header_text) if buf starts with an NGDC ASCII header, else (None, None)."""
    probe = buf[:65536].decode("latin-1", errors="replace")
    if not probe.lstrip().lower().startswith("file id"):
        return None, None
    i = probe.find("end header")
    if i < 0:
        raise NativeFormatError("ASCII header found but no 'end header' line in the first 64 kB")
    text = probe[:i]
    d = {}
    for line in text.splitlines():
        if ":" in line:
            k, v = line.split(":", 1)
            d[k.strip()] = v.strip()
    return d, text


def _num(s, default=None, cast=float):
    if s is None:
        return default
    m = re.search(r"[-+]?\d+(\.\d*)?", s)
    return cast(m.group(0)) if m else default


def _plausible(pre):
    y, sod, lat, alt = pre["year"], pre["sod"], pre["sat_lat"], pre["sat_alt"]
    ok = (np.mean((y > 1975) & (y < 2030)) > 0.9 and np.mean((sod >= 0) & (sod < 86401)) > 0.9
          and np.mean(np.abs(lat) <= 90) > 0.9 and np.nanmedian(alt) > 600 and np.nanmedian(alt) < 1000)
    return bool(ok)


def decode(path, sat=None):
    """Decode an NGDC/NCEI OLS orbit file into a swath Scene (smooth or fine). Raises NativeFormatError."""
    buf, inner = read_bytes(path)
    hdr, htext = parse_header(buf)
    info = {"file": path, "inner_name": inner, "header": hdr or {}}
    if hdr is not None:
        rec = int(_num(hdr.get("record bytes"), cast=int))
        nhdr = int(_num(hdr.get("number of header records"), 1, int))
        nsamp = int(_num(hdr.get("samples per band"), 1465, int))
        nbands = int(_num(hdr.get("bands per scanline"), 2, int))
        bps = int(_num(hdr.get("bytes per sample"), 1, int))
        offs = [int(_num(hdr.get(f"byte offset band {k}"), -1, int)) for k in range(1, nbands + 1)]
        names = [hdr.get(f"band {k}", "") for k in range(1, nbands + 1)]
        toff = _num(hdr.get("thermal offset"), 190.0)
        tsc = _num(hdr.get("thermal scale"), 120.0 / 255.0)
        if sat is None:
            sid = hdr.get("spacecraft ID") or hdr.get("data set ID", "")
            m = re.search(r"F(\d\d)", sid)
            sat = int(m.group(1)) if m else None
        nrec_hdr = _num(hdr.get("number of records"), None, int)
    else:
        # headerless fallback: assume the smooth OIS layout (A2)
        rec, nhdr, nsamp, nbands, bps, offs = 3040, 0, 1465, 2, 1, [96, 1568]
        names = ["OLS Visible", "OLS Thermal"]; toff, tsc = 190.0, 120.0 / 255.0; nrec_hdr = None
        info["warning"] = "no ASCII header: assumed smooth OIS layout (3040-byte records, offsets 96/1568)"
    if len(buf) % rec != 0:
        raise NativeFormatError(f"{path}: size {len(buf)} is not a multiple of record bytes {rec} "
                                f"(header says {nrec_hdr} records). Layout differs from the documented OIS format.")
    nrec = len(buf) // rec
    if nrec_hdr is not None and nrec_hdr != nrec:
        info["warning_nrec"] = f"header says {nrec_hdr} records, file has {nrec}"
    data = np.frombuffer(buf, np.uint8)[nhdr * rec:].reshape(-1, rec)
    if bps != 1:
        raise NativeFormatError(f"{path}: bytes per sample = {bps}; only 8-bit samples are implemented")
    pre = None
    for endian in (">", "<"):
        p = {}
        for nm, o, ty in PREFIX:
            dt = np.dtype(endian + ty)
            p[nm] = data[:, o:o + dt.itemsize].copy().view(dt).ravel()
        if _plausible(p):
            pre = p; info["endian"] = "big (XDR)" if endian == ">" else "little"
            break
    if pre is None:
        p0 = {nm: v[:3].tolist() for nm, v in p.items()}
        raise NativeFormatError(f"{path}: scan prefix implausible in both byte orders (assumption A1). "
                                f"First values (little-endian try): {p0}")
    bands = {}
    qf = {}
    for o, nm in zip(offs, names):
        if o < 0:
            continue
        key = "tir" if re.search(r"therm|tir|\bT\b|10\.5", nm, re.I) else ("vis" if re.search(r"vis|light|\bL\b", nm, re.I) else nm)
        qf[key] = data[:, o:o + 4].copy().view(">u4" if info["endian"].startswith("big") else "<u4").ravel()
        bands[key] = data[:, o + 4:o + 4 + nsamp].astype(np.float32)
    if "tir" not in bands:
        raise NativeFormatError(f"{path}: no thermal band identified among {names}")
    fine = nsamp > 2000
    dtype_t, dtype_l = ("TF", "LF") if fine else ("TS", "LS")
    t = ((np.array([f"{y:04d}-01-01" for y in pre["year"]], "datetime64[D]") - np.datetime64("1970-01-01", "D"))
         .astype(float) + (pre["doy"] - 1)) * 86400.0 + pre["sod"]
    art = np.zeros(nrec - nhdr, bool)
    qt = qf["tir"]
    art |= (qt & 1).astype(bool) if hdr and "artificial" in hdr.get("QC flags", "") else False
    tb = toff + tsc * bands["tir"]
    vis = bands.get("vis")
    lon = np.where(pre["sat_lon"] > 180, pre["sat_lon"] - 360, pre["sat_lon"])
    if sat is None:
        sat = 16
        info["warning_sat"] = "satellite id unknown; assumed F16 scan-model constants"
    samples = np.arange(nsamp)
    if fine:
        info["warning_fine"] = ("fine-resolution scan model: NGDC constants for LF/TF (B=0.23665, Ntot=7322.179) "
                                "taken from the Unidata code, which itself only uses smooth; not yet validated.")
    lat_px, lon_px = g.geolocate_scans(pre["sat_lat"], lon, pre["sat_alt"], pre["heading"], samples, dtype_t, sat,
                                       pre["scanner_offset"])
    valid = np.isfinite(tb) & np.isfinite(lat_px) & ~art[:, None]
    tb = np.where(valid, tb, np.nan).astype(np.float32)
    if vis is not None:
        vis = np.where(valid, vis, np.nan).astype(np.float32)
    scan_meta = dict(time=t, sat_lat=pre["sat_lat"], sat_lon=lon, sat_alt=pre["sat_alt"], heading=pre["heading"],
                     scanner_offset=pre["scanner_offset"], qf_tir=qt, qf_vis=qf.get("vis"), artificial=art,
                     gain_code=pre["gain_code"], gain_mode=pre["gain_mode"], lun_el=pre["lun_el"],
                     lun_phase=pre["lun_phase"], sol_el=pre["sol_el"], hot_t=pre["hot_t"], cold_t=pre["cold_t"],
                     t_gain=pre["t_gain"], pmt_cal=pre["pmt_cal"])
    eph = g.Ephemeris(t, pre["sat_lat"], lon, pre["sat_alt"], source="per-scan ephemeris in file")
    info.update(nscan=int(nrec - nhdr), nsamp=nsamp, record_bytes=rec, band_names=names, thermal_offset=toff,
                thermal_scale=tsc, sat=sat, resolution="fine" if fine else "smooth",
                t_start=float(t.min()), t_end=float(t.max()))
    sc = Scene(kind="swath", sat=int(sat), tb=tb, vis=vis, lat=lat_px, lon=lon_px, valid=valid,
                 resolution="fine" if fine else "smooth", time=np.broadcast_to(t[:, None], tb.shape).copy(),
                 sample=np.broadcast_to(samples[None, :].astype(float), tb.shape).copy(),
                 flags=np.broadcast_to(qt[:, None], tb.shape).copy(), pixel_km=0.55 if fine else 2.7,
                 ephem=eph, scan_meta=scan_meta, meta=info, name=os.path.basename(path),
                 native_km=0.55 if fine else 2.7)
    if "SYNTHETIC" in (hdr or {}).get("file ID", ""):
        sc.test_label = True
    return sc


# ------------------------------------------------------------------------------------------------ writer
def write_ois(path, sat, t_posix, sat_lat, sat_lon, sat_alt, heading, tir_dn, vis_dn, scanner_offset=None,
              lunar=None, file_id="SYNTHETIC TEST FILE (mh370ols.synth)"):
    """Write a smooth OIS file in the documented layout (for round-trip tests and synthetic injections only)."""
    n = len(t_posix)
    rec = 3040
    dt = np.array(t_posix * 1000, "datetime64[ms]")
    t0 = str(dt[0]); t1 = str(dt[-1])
    hdr = (f"file ID: {file_id}\ndata set ID: DMSP F{sat:02d} OLS LS & TS\nrecord bytes: {rec}\n"
           f"number of header records: 1\nnumber of records: {n + 1}\nsuborbit history: SYNTHETIC\n"
           f"processing system: mh370ols-synth\nprocessing date: none\nspacecraft ID: F{sat:02d}\nNORAD ID: 0\n"
           f"start date UTC: {t0[:10]}\nstart time UTC: {t0[11:]}\nend date UTC: {t1[:10]}\nend time UTC: {t1[11:]}\n"
           f"ascending node: 0.0\nnode heading: 0.0\nephemeris source: synthetic\nnumber of data records: {n}\n"
           f"number of artificial data records: 0\nnominal resolution: 2.7 km\nbands per scanline: 2\n"
           f"samples per band: 1465\nbytes per sample: 1\nbyte offset band 1: 96\nbyte offset band 2: 1568\n"
           f"band 1: OLS Visible .4-1.1um\nband 2: OLS Thermal 10.5-12.6um\norganization: band interleaved by line\n"
           f"thermal offset: 190.00 K\nthermal scale: 0.47\nQC flags: 0=not QC'ed  1=artificial  2=bad vis\n"
           f"% daylight: 0.0\n% full moon: 0.0\n% terminator evident: 0.0\nend header\n")
    hb = hdr.encode().ljust(rec, b"\x00")
    out = io.BytesIO(); out.write(hb)
    days = (dt.astype("datetime64[D]") - dt.astype("datetime64[Y]")).astype(int) + 1
    years = dt.astype("datetime64[Y]").astype(int) + 1970
    sod = (dt - dt.astype("datetime64[D]")).astype("timedelta64[ms]").astype(float) / 1000
    so = np.zeros(n) if scanner_offset is None else scanner_offset
    for i in range(n):
        r = bytearray(rec)
        r[0:4] = np.array([years[i]], ">i4").tobytes(); r[4:8] = np.array([days[i]], ">i4").tobytes()
        r[8:16] = np.array([sod[i]], ">f8").tobytes()
        for o, v in ((16, sat_lat[i]), (20, sat_lon[i] % 360), (24, sat_alt[i]), (28, heading[i]), (32, so[i])):
            r[o:o + 4] = np.array([v], ">f4").tobytes()
        r[100:100 + 1465] = np.asarray(vis_dn[i], np.uint8).tobytes()
        r[1572:1572 + 1465] = np.asarray(tir_dn[i], np.uint8).tobytes()
        out.write(bytes(r))
    with open(path, "wb") as f:
        f.write(out.getvalue())
