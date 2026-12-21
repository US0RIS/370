# E18: How rare was the observation gap?

**Question (user):** "There seems to be a special lack of information exactly where we need it (that part of the sky at
that time). How rare is that lapse?" We treated this as a falsifiable question with pre-registered metrics and nulls
(`FREEZE.md`, written before any MH370 value was computed; deviations D1–D3 listed there).

**Answer, in one line:** for satellite imagers (class 1) the gap is **ordinary**. MH370's coverage sits between the
27th and 73rd percentile of every pre-registered null (time-shifted copies of the same route, random flight-like tracks in three
oceans, and real 2014 long-haul overwater routes). The only class outside the 5–95 % band is the night-light subclass,
and there MH370 was **better** observed than usual. The radar/ADS-B gap and the hourly Inmarsat cadence are
structural: every remote-ocean flight has them. The real limit is the 2014 polar-orbiter constellation itself: a
scan every ~1.5 h, gaps of 1.5–3 h at any ocean point, and 4–8 km geostationary pixels. MH370 was not singled out.

## Method (short)
* **Trajectories.** `T_post`: 600 draws from the E02 posterior (19:41–00:19), preceded by the straight connector from the
  18:22:12 radar fix. `T_viirs`: the E05 route to the 18:55:37 pixel, then 185.9° rhumb lines to the four E05 end points.
* **Class-1 constellation (no weather-satellite TLEs are reachable), all fitted here and validated on held-out days:**

| platform (imager, half-swath) | orbit source | held-out check |
|---|---|---|
| SNPP (VIIRS 1520 km) | IMERG ATMS swath times (Hough + LSQ, `fit_orbits.py`) | 14 Mar: median −3.6 s. Pixel control: scan 18:56:16, 555 km off-nadir (true 18:55:37: **+39 s systematic**) |
| Aqua (MODIS 1165 km) | IMERG AMSR2 → GCOM-W1 orbit, Aqua 180 s behind on the same track ([ISSFD 2012](https://issfd.org/ISSFD_2012/ISSFD23_FDOP2_5.pdf): 79.5–259.5 s box; [AMS 2013](https://ams.confex.com/ams/93Annual/webprogram/Manuscript/Paper224151/130130_AMS2013_GCOM_extended%20abstract.pdf): "about 3 minutes") | GCOM-W1 14 Mar −4.0 s |
| NOAA-18, NOAA-19, MetOp-A/B (AVHRR 1450 km) | IMERG MHS cells. Four orbits extracted iteratively. Identity from period/LTDN (MetOp 101.36 min, LTDN 9:30; NOAA 102.05 min, LTDN 1:49 / 3:55) | 14 Mar +0.6…+3.8 s. **Independent check (E14 L3U per-pixel times):** NOAA-18 20:45–20:50 (ours 20:46–20:50), NOAA-19 ~19:15 (ours 19:13) |
| DMSP F16/F17/F18 (OLS 1500 km) | SPDF SSJ 1-s ephemeris (fit 1/7/15 Mar) | 4/8/10 Mar: 0.7–3.1 s rms |
| DMSP **F15** (OLS 1500 km) | CSU SSM/I FCDR spacecraft sub-points (E14 route; fit 1/7/15 Mar) | 10 Mar: 21 km (~3 s) rms. Control: 20:29:17–20:35:02 (E14: 20:29–20:36) |
| Terra (MODIS) | Space-Track TLEs (D008) + SGP4 | — |
| TRMM (VIRS 360 km) | IMERG TMI | 14 Mar −14 s |

  Not modelled: NOAA-15/16 AVHRR, FY-3, tasked optical/SAR, Landsat (day only, 185 km), and the CALIPSO lidar (70 m footprint).
  Class-1 coverage is therefore a lower bound, equally for MH370 and for every null.
* **Event:** the imager's scan line crosses the aircraft position within the half-swath (20-s grid). Thermal channels
  count at any hour. **1L** = VIIRS DNB / OLS-VIS with the sun < −6° at the aircraft.
* **Metrics (FREEZE):** F10 = fraction of minutes within ±10 min of a class-1 scan; Gmax = longest unscanned interval
  in the 357-min window; N = number of scans.
* **Sun/Moon:** own low-precision ephemeris (`sunmoon.py`; checked against the 1/8/16 Mar 2014 phases).

## Results

### MH370 itself (`mh370_values.json`)
Class-1 scans of the posterior (fraction of paths imaged): **SNPP VIIRS 18:56** (1.00), **Aqua MODIS 19:10** (1.00),
**NOAA-19 AVHRR 19:13** (1.00), **F15 OLS 20:29–20:35** (1.00), **NOAA-18 AVHRR 20:46–20:50** (≈1.00 geometrically, at
1,330 km off-nadir near the swath edge; E14 found 36 % inside the Australian-received HRPT swath), **F16 OLS 22:22–22:28**
(1.00), **F17 OLS 23:20–23:26** (1.00). MetOp, Terra, TRMM and F18: none.

| class | MH370 (T_post) | VIIRS route |
|---|---|---|
| 1 F10 / Gmax / N | 0.32 / **97 min** (20:50→22:26) / 7.3 | 0.32 / 97 min / 7.3 |
| 1L (night lights) F10 / Gmax | 0.20 / 114 min | 0.22 / 113 min |
| 2 GEO, VZA ≤ 60° | 100 % of minutes; best is FY-2D (median VZA 17°, ~4.2 km IR pixel) | 100 % |
| 3 radar sites (250 NM) / any land 250 NM / JORN notional | 18 % (last 19:21) / 31 % (last 21:20, Cocos) / 4.5 % | 16 % / 22 % / 0 |
| 4 Inmarsat | BTO at 18:25–18:28, 19:41, 20:41, 21:41, 22:41, 00:11, 00:19; longest BTO gap 22:41→00:11 = 90 min (protocol) | same |

Illumination: the Moon (43 % illuminated, first quarter on 8 Mar 13:27) was **below the horizon at every posterior
position for the whole flight**. The sun was below −6° until ~23:27 UTC, so the last ~50 min were in twilight.

### Headline percentiles, class 1 (`percentiles.json`, `fig_nulls.png`)
p(F10) = P(null ≤ MH370); p(Gmax) = P(null ≥ MH370). Small p = MH370 unluckier than the null.

| null | n | p(F10) | p(Gmax) | null median F10 / Gmax |
|---|---|---|---|---|
| N1 time shift (same route, every 30 min, 1–14 Mar) | 672 | 0.61 | 0.69 | 0.30 / 110 min |
| N1 night-only shifts | 140 | 0.61 | 0.93 | 0.30 / 130 |
| N1 same time of day, other days | 28 | 0.32 | 0.54 | 0.33 / 97 |
| N2 Indian Ocean random tracks, same UTC | 1500 | 0.40 | 0.42 | 0.35 / 95 |
| N2b Indian Ocean, same local time | 1500 | 0.27 | 0.27 | 0.36 / 88 |
| N2 Indian Ocean, > 500 km from land | 120 | 0.33 | 0.28 | 0.36 / 92 |
| N2 South Pacific / N2b | 1500 | 0.67 / 0.18 | 0.73 / 0.30 | 0.28 / 136; 0.38 / 91 |
| N2 South Atlantic / N2b | 1500 | 0.44 / 0.11 | 0.37 / 0.15 | 0.34 / 88; 0.38 / 86 |
| N3 22 real routes × 672 departures | 14784 | 0.40 | 0.48 | 0.34 / 95 |
| VIIRS route, N1 | 672 | 0.62 | 0.62 | 0.30 / 106 |

**Every class-1 percentile is inside the pre-registered "ordinary" band (0.05–0.95).** The least favourable comparison
is with the same local time in the South Atlantic (p = 0.11–0.15): at that hour, at higher latitudes, orbit convergence gives more passes.
* **1L (night lights):** N1 p(F10) = 0.96, p(Gmax) = 0.97 (night-only 0.97/0.99). By the pre-registered rule this is
  **"unusually well observed"**. The SNPP DNB pass (18:56) and three OLS passes (F15 20:32, F16 22:26, F17 23:24) all fell in darkness. Against Indian
  Ocean random tracks: 0.64/0.66 (ordinary).
* **Class 2:** MH370 was in view of a GEO imager at VZA ≤ 60° for 100 % of the flight. 68 % of Indian Ocean random tracks
  also were (the null is degenerate, D3). The Pacific and Atlantic are not comparable, because only Indian Ocean–region
  GEOs are modelled. The limit is resolution (4–8 km pixels, 30–60 min cadence), not coverage.
* **Class 3:** 31 % of minutes within 250 NM of any land, vs Indian Ocean null median 29 % (p = 0.55), South Pacific 36 %
  (p = 0.44), South Atlantic 23 % (p = 0.64). **Ordinary.** Notional radar coverage by published sites ended at ~19:21,
  as for any southbound flight leaving the Andaman Sea.

### Map (`fig_basin_unobserved.png`, `basin_unobserved_1deg.geojson`, `basin_summary.json`)
For fixed ocean points, 7 Mar 18:00–8 Mar 01:30, the longest interval with no class-1 scan is: median **1.56 h**
over the whole ocean (p10 1.28, p90 2.89, max 4.3 h). No ocean cell went unscanned. In the corridor (85–100°E, 40°S–10°N) it is
median 1.56 h, p90 2.20, max 2.61 h, i.e. **not darker than the basin**. By latitude the gap grows from 1.3–1.4 h
at 40–60°S to 2.2–2.6 h in the tropics (polar orbits converge at high latitude). The right panel (time × latitude at
88–96°E) shows the aircraft crossing the scan stripes at the same rate as a fixed point would.

### Forced vs chance (`sensitivity.json`, `fig_timeshift.png`)
* **Forced (the same for any flight):**
  * The 2014 constellation: ~11 imagers, sun-synchronous at a few node times (LTDN ~1:30 SNPP/Aqua, 1:49 NOAA-19,
    3:03 F15, 3:55 NOAA-18, 4:56 F16, 5:58 F17, 7:55 F18, 9:30 MetOp). These set a floor of Gmax ≈ 75–100 min.
  * The time of night/local time. In N1, **58 % of the Gmax variance is explained by start time of day** (the median
    profile runs from 88 to 179 min). Only **4 % is explained by the date**, and 38 % is interaction.
    MH370's 18:22 UTC start (00:48 local at 96.5°E) lies in the most favourable part of the cycle (18–24 UTC starts: Gmax ≈ 90–100 min).
  * Latitude: tropical segments get fewer scans.
  * No radar or ADS-B beyond ~250 NM from land in 2014 (no space-based ADS-B before 2019).
  * Inmarsat hourly log-on interrogation.
  * Night only matters for 1L and for reflective-only sensors. Class 1 thermal is unaffected. The Moon being down affects
    moonlit-cloud/contrail detection in DNB/OLS-VIS, not the aircraft's lights.
* **Chance (orbit phase):** at a fixed start time, the day-to-day SD of Gmax is ~21 min (F10 ~0.05). For MH370's own
  geometry:
  * departure −1 h: Gmax 97, F10 0.29;
  * **+1 h: Gmax 112, F10 0.24, N 4.5 (worse)**;
  * −3 h: Gmax 167 (worse);
  * +3 h: 127 (worse);
  * the same start on 1–14 Mar: Gmax 77–117 (MH370 97, rank 8th–15th of 14 days).

  Chance did not work against MH370. Most nearby departures would have had **longer** gaps.
* **Which passes matter:** leave-one-out shows Gmax rests on F16 (without it, 145 min), NOAA-18 (113) and F17 (112).
  With 0.8× usable half-swaths (edge pixels degraded), MH370 Gmax = 113 min, and the percentiles stay ordinary
  (N1 p = 0.69; IO p = 0.42).

## Caveats
* **Unmodelled imagers** (NOAA-15/16 AVHRR, FY-3, MetOp at other times, tasked high-resolution optical/SAR) can only
  add coverage, for MH370 and the nulls alike. Whether pixels were *archived* is not modelled. F16/F17 OLS full
  resolution needs a NOAA request (E13). NOAA-18 HRPT was received for only 36 % of the posterior (E14), but GAC should
  exist globally (not verified).
* "Observed" means geometrically imageable, not detectable. E11/E14 put per-pass detection odds for a young contrail or
  lights at a few percent. The question here is how often the place was looked at, not whether the aircraft could be seen.
* Orbit-timing systematics: about ±40 s for IMERG-derived orbits (SNPP pixel control +39 s). This is negligible against
  97-min gaps. The NOAA-18 versus NOAA-19 labels are confirmed by E14's L3U pass times. MetOp-A versus MetOp-B is not resolved
  (neither imaged MH370).
* **GEO positions** (Meteosat-7 57.5°E, Kalpana-1 74°E, INSAT-3D 82°E, FY-2D 86.5°E, FY-2E 105°E, MTSAT-2 145°E) come from public
  listings and were not re-fetched (EUMETSAT, JMA, MOSDAC and NSMC hosts are blocked or need accounts). E14's GridSat-B1
  frames list MTSAT-1R rather than MTSAT-2 at 145°E. That does not change the class-2 result.
* **Radar sites** are an approximate compiled list (coordinates ~0.05°), with a uniform 250 NM horizon. "Any land within 250 NM"
  is a generous upper bound (Cocos had no published surveillance radar).
* **JORN was reportedly not operating that night, but we found no primary source for this.** Web searches found only blog and forum
  speculation ([mh370research blog](https://mh370research.blogspot.com/2014/06/jorns-detection-range-and-mh370.html),
  [PPRuNe](https://www.pprune.org/8379459-post4178.html)). The Senate Estimates pages
  ([2014-15 budget estimates](https://aph.gov.au/Parliamentary_Business/Senate_Estimates/fadtctte/estimates/bud1415/index))
  were not checked line by line. JORN's notional fan would in any case have covered only ~4.5 % of the posterior minutes.
* **AIS ship-traffic climatology (class 4):** not obtained. No open 2014 AIS density host was identified, and none was
  probed. The XBT result (E11, one ship ≥ 800 km away) stands.
* **N3 uses real route geometry, not 2014 timetables** (no open schedule source). Four short routes were dropped (D2).
* Null tracks are straight great circles at 480 kt. MH370's posterior also bends little after 19:41.

## Files
* Code: `imerg_cells.py`, `orbits.py`, `fit_orbits.py`, `fit_dmsp.py`, `fit_f15.py`, `constellation.py`, `trajectories.py`,
  `sunmoon.py`, `geo_radar.py`, `engine.py`, `run_mh370.py`, `run_nulls.py`, `analyze.py`, `sensitivity.py`,
  `basin_map.py`, `fig_nulls.py`.
* Outputs: `orbits_imerg_fit.json`, `orbits_dmsp_fit.json`, `mh370_values.json`, `percentiles.json`, `sensitivity.json`,
  `basin_summary.json`, `basin_unobserved_1deg.geojson`, figures `fig_basin_unobserved.png`, `fig_nulls.png`,
  `fig_timeshift.png`.
* Cache: `data/cache/e18/` (tracks, null arrays, the 0.5° basin grid), `data/cache/imerg/e18_cells.npy`,
  `data/cache/dmsp_eph/mar2014/`, `data/cache/e18/ssmi_f15/`.
* Reproduce: `python3 imerg_cells.py; python3 fit_orbits.py; python3 fit_dmsp.py; python3 fit_f15.py; python3 run_mh370.py;
  python3 run_nulls.py; python3 basin_map.py; python3 analyze.py; python3 sensitivity.py; python3 fig_nulls.py`.

## Status
**Established (model-conditional on the 2014 constellation modelled here): the observation gap was ordinary.** It is a
structural property of remote-ocean flight in 2014 (orbit cadence, latitude, no surveillance beyond the coast), not a
rare coincidence of place and time. If anything, MH370 was imaged slightly more often than typical in the night-light sense.
