# DMSP OLS data formats handled by `mh370ols` (notes, sources, assumptions)

NOAA NCEI could not be read directly: `www.ncei.noaa.gov` and `ngdc.noaa.gov` are blocked from this environment.
Everything below comes from openly mirrored sources, which are listed. Each claim is graded:
**V** = verified here on real files; **D** = documented by an authoritative secondary source (code or readme) but not
verified on a real NCEI file; **A** = our assumption.

## 1. NGDC/NCEI OLS archive orbit files ("OIS" and relatives), the expected native delivery

**Sources.** Unidata netCDF-Java `ucar.nc2.iosp.dmsp` (DMSPHeader.java, DMSPiosp.java; written for "NOAA/NGDC DMSP
archive format ... only OIS (OLS Integrated Smooth) data files"), fetched from
`raw.githubusercontent.com/Unidata/thredds/master/cdm/src/main/java/ucar/nc2/iosp/dmsp/`. Also its tutorial page
IospDmsp.html and the sample header `IospDmsp.sampleHeader.txt` (F14, 2003-07-19 22:30, `F14200307192230.OIS`).
NCEI product page snippet (via web search): "An archive file contains an orbit header, and data records organized by
scan line"; "OLS data are decompressed, reordered, restructured and deinterleaved"; "A low resolution scan line
consists of 1,465 visible pixels, 1,465 IR pixels, satellite ephemeris, a quality assessment and other satellite and
astronomical parameters."

**Structure (D).**
* The file is a sequence of fixed-length records of `record bytes` (3040 in the smooth example). The first
  `number of header records` (1) records are ASCII text, `title: value` per line, ending with the line `end header`.
  Fields in the example: file ID, data set ID (`DMSP F14 OLS LS & TS`), record bytes, number of header records,
  number of records, suborbit history, processing system/date, spacecraft ID, NORAD ID, start/end date and time
  UTC, start/end lat,lon, sub-solar and lunar coordinates, ascending node, node heading, ephemeris source (NORAD),
  number of data records, number of artificial data records, nominal resolution (2.7 km), bands per scanline (2),
  samples per band (1465), bytes per sample (1), byte offset band 1 (96) / band 2 (1568), band names (OLS Visible
  .4-1.1um / OLS Thermal 10.5-12.6um), organization (band interleaved by line), thermal offset (190.00 K), thermal
  scale (0.47), QC flags (0=not QC'ed 1=artificial 2=bad vis), % daylight / full moon / terminator evident.
* Each data record is one scan line in XDR (big-endian) encoding (the header file `dda.x` is an XDR descriptor):

| offset | type | field |
|---|---|---|
| 0 | int | year |
| 4 | int | day of year |
| 8 | double | seconds of day |
| 16 | float | geodetic latitude of the satellite (deg) |
| 20 | float | longitude (0–360) |
| 24 | float | altitude (km) |
| 28 | float | heading (deg **west of north**) |
| 32 | float | scanner offset (rad) |
| 36 | u_char (4 bytes) | scan direction |
| 40–56 | float ×5 | solar elevation, solar azimuth, lunar elevation, lunar azimuth, lunar phase |
| 60 | float | gain code (dB) |
| 64, 68 | u_char | gain mode (0 linear, 1 log), gain sub-mode |
| 72–88 | u_char ×5 | hot-T / cold-T cal segment IDs, hot-T cal, cold-T cal, PMT cal |
| 92 | float | T-channel gain (dB) |
| 96 | u_int | visible scan quality flag |
| 100 | 1465 bytes (padded to 1468) | visible pixels, 6-bit (0–63) |
| 1568 | u_int | thermal scan quality flag |
| 1572 | 1465 bytes (padded) | thermal pixels, 8-bit |

  So 1572 + 1468 = 3040.
* Calibration (D): T = 190 K + DN·(120/255) K, i.e. "a temperature range of 190 to 310 Kelvins in 256 equally spaced
  steps. Onboard calibration is performed during each scan". The header carries `thermal offset 190.00 K` and
  `thermal scale 0.47`. The visible channel is relative 0–63 under gain control. At night the telescope pixels are replaced by PMT values.
* Scan timing (D): about 691 records in 290 s in the example, i.e. one smooth line per ~0.42 s (2.8 km along track).
* Geolocation (D): the Unidata/NGDC model (E. R. Davis 1994), implemented in `mh370ols/geometry.py`:
  `angle(s) = 1.00967·cos(s/Ntot·2.66874 + B) − scannerOffset`, with Ntot = 1464.436 (smooth) or 7322.179 (fine).
  B = 0.23686 (LS; TS for F16–F20), 0.23591 (TS F11–F15), 0.23665 (fine). The line of sight runs from the satellite
  through the tangent-plane point at alt·tan(angle) along up × heading, intersected with the ellipsoid. Our code differs
  from the Java in three ways: it returns geodetic (not geocentric) latitude, it uses WGS-84, and it is vectorised.

**Implementation:** `mh370ols/formats/native.py::decode`. Assumptions and failure behaviour:
* A1 (A) Fine-resolution files (LF/TF, 7322 samples, 0.55 km) use the same 96-byte scan prefix, with band offsets and
  sample counts taken from the header. The scan prefix is checked for plausibility (year, day, monotone seconds,
  |lat| ≤ 90, altitude 600–1000 km). If the check fails, decode raises `NativeFormatError` and prints the first decoded
  values, so the layout can be fixed in minutes once a real file is in hand.
* A2 (A) If there is no ASCII header, decode assumes the smooth layout (3040-byte records, offsets 96/1568) and warns.
* A3 (A) Big-endian is tried first, then little-endian.
* A4 (A) .gz/.bz2/.xz/.zip/.tar/.Z are unpacked transparently. A multi-member archive must be unpacked by the user,
  and decode says so.
* A5 (D/A) Records flagged artificial (QC flag bit 1, when the header documents it) are masked.
* A6 (A) Thermal DN 0 is treated as valid (190 K). It is therefore "opaque high cloud" for S1, which is conservative.
* The NGDC files may be named `F16201403072128.OIS` or `.n.OIS` (example `F14200307192230.n.OIS`). Format detection
  uses content (an ASCII header starting with `file ID`), not the name.

**Verified (V) only by round trip:** `mh370ols.synth` writes this layout and `decode` reads it back. The round-trip
geolocation reproduces the source grid to ≤ 0.5 K for 99.99 % of 31,558 test pixels. This shows self-consistency only.
**No real NCEI OIS file has been decoded yet.**

**Possible alternative deliveries (A):** NCEI may convert to netCDF (`formats/ncdf.py` recognises the Unidata
variable set `infraredImagery`, `visibleImagery`, `secondsOfDay`, `satEphem*`, `scannerOffset`, plus generic name
heuristics). It may also deliver TeraScan TDF or another internal format. For TDF no decoder exists here.
`python -m mh370ols inspect <file>` prints the header, layout and plausibility diagnostics for any delivery.

## 2. EOG / World Bank "Light Every Night" GeoTIFFs (open proxy; `formats/eog.py`)
Source: `onl/wb-light-every-night-readme.md` in github.com/worldbank/OpenNightLights (raw file read). Files
`F{ss}{YYYYMMDDHHMM}.night.OIS.{vis,tir,samples,flag,li}.co.tif`. The time in the name is the start of the night
segment, at minute precision. EPSG:4326 at 30″ (0.00833°). F15 2014 is 16801 × 18721 cells. Overviews exist at 2–127×.

| layer | type | meaning | nodata |
|---|---|---|---|
| vis | uint8 | 0–63 DN | 255 |
| tir | uint8 | T = 190 + 0.4706·DN | 255 (not unique) |
| samples | uint16 | smooth sample position 1..1465 along the scan | 0 |
| flag | uint16 | bits: 0 CLOUD1, 1 LIGHT1, 2 GLARE, 3 bad scan/lightning, 4 PIXEL_CENTER, 5 DAYTIME, 6 NIGHT_MARGINAL, 7 LIGHT2, 10 CLOUD2, 11 ZERO_LUNAR_ILLUM, 12 FIXED_GAIN, 13 CLOUDS_UNKNOWN, 15 NO_DATA | 2^15 |
| li | float32 | lunar illuminance (lux) | −1 (−999.3 observed) |

**Verified here (V):**
* The `samples` layer is the smooth scan-sample index. For each grid cell, the sample number predicted from our scan model
  and the SSJ orbit was compared with the layer (run_tests T1, every 8th cell of the whole orbit; 5 / 50 / 95 % of the
  residual): F16 2010-03-07 21:33, −2.0 / 0.0 / +2.9 samples (n = 82,674); F18 2013-03-07 13:15, −0.9 / +0.7 / +4.4
  samples (n = 85,937). One smooth sample is ~2 km, so this is ≤ ~1–2 pixels. This validates the scan model, the SSJ
  orbit and the EOG geolocation together, in the cross-track direction. It cannot test along-track timing: a timing error
  moves pixels along track and changes the sample number only through Earth rotation (≈0.46 km/s·cos lat).
* Pixel times are not in the files. With an ephemeris they are computed as the root of the along-track condition. Without
  an ephemeris (F15 2014: no SSJ after 2009, no TLE available here) the scene can be processed for census and
  injection, but not for posterior matching.
* The cells oversample the 2.7 km pixels by ~3×. Bit 4 marks cells at a native pixel centre.

## 3. SSJ ephemeris (`geometry.Ephemeris.from_ssj_cdf`)
NASA SPDF DMSP SSJ CDF: `Epoch` (1 s), `SC_GEOCENTRIC_LAT/LON` (deg), `SC_GEOCENTRIC_R` (km), `SC_ECI`. These are
converted geocentric → ECEF → geodetic. F16 SSJ ends in 2014 on SPDF, so the open F16 2016–2017 OLS orbits have no
ephemeris here. F16 2010 and F18 2013 do (`data/cache/dmsp_eph/f16_20100307.cdf`, `f18_20130307.cdf`).
