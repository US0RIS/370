# E13: DMSP OLS thermal imagery of the southern corridor (F15, F16, F17)

**Question:** which DMSP night passes imaged MH370's possible positions after 19:41, exactly when, and can the
thermal (10.5–12.6 µm) imagery be obtained?

## Pass timing (established; `passes.py`, `passes.json`)
Ephemeris: NASA SPDF DMSP SSJ CDF files (1-s geocentric lat/lon), 7 Mar 2014, F16/F17/F18
(`spdf.gsfc.nasa.gov/pub/data/dmsp/dmspfNN/ssj/precipitating-electrons-ions/2014/`). No F15 SSJ/SSM files exist on
SPDF after 2009 (checked 2026-12-21).

| satellite | corridor centre (27.5°S 92.5°E) inside OLS swath | scan time of the E02 posterior aircraft positions | aircraft positions | median off-nadir |
|---|---|---|---|---|
| **F16** | 22:23:48–22:31:19 | **22:22:40–22:28:00** | 27.7–10.6°S, 85.9–97.7°E | 210 km |
| **F17** | 23:19:54–23:27:23 | **23:20:40–23:26:20** | 35.0–18.0°S, 83.1–99.6°E | 200 km |
| F18 | none 19:00–00:30 | — | — | — |

Every sampled LNAV and CTT posterior path from E02 (weighted by mode; CTH excluded, weight 0.05) lies inside both
swaths. The reported "0.953" equals the LNAV + CTT weight share, so all of those samples are covered. No DMSP swath
covered the 18:22–19:41 northern segment box (2–9°N, 90–97°E) between 17:30 and 20:00.
This identifies E11's unattributed "SSMIS pass at 22:22–22:27" as **F16**.

**Consequence:** two independent thermal snapshots, about 58 min apart, each covering the whole corridor near nadir
(OLS smooth 2.7 km, fine 0.55 km). A young contrail or a persistent-contrail segment at a determinable time would
be a timed position fix. Prior expectation is modest: E11 estimates a 3–9% detection chance in OLS thermal. ERA5
gives a 0.29 chance of short-lived contrails, only at FL380 and above. E10's fuel-selected altitude is FL345–425,
median about FL390, which slightly favours contrail formation.

## Data availability
* **F16 / F17 OLS 2014 orbits: not in any open archive found.** The World Bank "Light Every Night" bucket
  (`s3://globalnightlight`, EOG-processed) holds F15 2012–2017, F16 2004–2010 and 2016–2017, F18 2010–2013, and no
  F17. NOAA NCEI holds the full OLS archive (1992–2025), but "access requires contacting ncei.info@noaa.gov"
  ([NCEI OLS product page](https://www.ncei.noaa.gov/products/dmsp-operational-linescan-system)).
  EOG (eogdata.mines.edu) needs a free login.
* **F15 OLS 2014: openly available** (`F152014/F15201403072006.night.OIS.{tir,vis,samples,flag,li}.co.tif`, 30″ grid).
  The 20:06 orbit is a descending night pass whose swath spans about 73–107°E at 32°S and covers the whole
  corridor. **Its UTC timing is not yet established.** There is no F15 ephemeris on SPDF after 2009. Two timing
  methods failed and are kept as negative results:
  (1) the night-segment-terminator method (`f15_timing.py`): EOG clips files at 75°N and 65°S, so the segment ends
  are not sun-defined;
  (2) the illuminance-elevation collapse method (`f15_timing_li.py`): ln(li) is not a single-valued function of
  solar elevation (rms 11.7 in ln), and the minimum is broad.
  Remaining routes: an F15 TLE from Space-Track (needs a login), or a lunar-geometry fit of the `li` layer.

## Status
Pass timing: **established**. Imagery for F16/F17: **inaccessible (request needed)**. F15: **data in hand, timing open**.

## Update (Round 3, E14)
F15 timing is now **resolved** in `experiments/E14_imagery_exhaustion/`, using the F15 SSM/I ephemeris (CSU FCDR on AWS) and an independently validated lunar-illuminance clock.
- Orbit F15201403072006 is descending: equator at 20:30:34 UTC (98.2°E).
- It scanned 100% of the E02 posterior at 20:29–20:36 UTC.
- The pixels were examined. There is no candidate, and the tests had no power at the expected contrail strength.
