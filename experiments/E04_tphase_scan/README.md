# E04 — Blind T-phase stack for an impact on the 7th arc (island seismometers)

**Data.** II.COCO (Cocos, 40 Hz, full day 8 Mar), G.AIS (Amsterdam I., 20 Hz, full day), II.DGAR (Diego
Garcia, 20 Hz, 00:10–02:10), mirrored miniSEED (registry D-seismic; secondary mirror of IRIS/GEOSCOPE data).

**Method.** Band-pass (COCO 3–12 Hz, AIS/DGAR 3–8 Hz), 1-s power, STA 20 s / LTA 300 s. Candidate sources
every 0.25° along the 00:19:30 BTO arc (sea level) from 40°S to 20°S. Origin times 00:19:30–00:35 every 10 s.
Hydroacoustic travel time = great-circle distance / 1.485 km/s, ±(2 % + 20 s) window + 40 s duration. Statistic =
max over the grid of Σ_stations log(max STA/LTA in window). **Empirical look-elsewhere-corrected null**:
the identical statistic with the whole time grid shifted by random offsets across 8 March (n ≈ 300; DGAR
limited to its 2-h record). Sensitivity: synthetic multiplicative STA/LTA boosts injected at random
(lat, t0) and recovered at the null 95 % threshold.

**Results (after bug fix — see below).**

| stations | real statistic | p (empirical) | 90 % recovery needs boost |
|---|---|---|---|
| COCO+AIS (primary, pre-specified) | 2.99 | 0.22 | ≈ 8× |
| COCO+AIS+DGAR | 4.03 | 0.69 | ≈ 5–8× |
| COCO | 1.61 | 0.61 | ≈ 8–12× |
| AIS | 1.38 | 0.18 | ≈ 12× |

**Negative result.** No impulsive T-phase-like arrival consistent with any 7th-arc impact at 20–40°S
stands above the day's background on these stations. Sensitivity is limited: only events producing
STA/LTA ≳ 5–8× in the 3–12 Hz band would be recovered, and the physical source level that corresponds to
is not calibrated (no catalogued positive-control T-phase was reachable; USGS/ISC are blocked). Paths to
DGAR cross the Ninetyeast Ridge and are probably blocked. The catalog (H084) estimates impact T-phases
as weak (seismic-magnitude equivalent ≈ 0.5–1.8), so this null is expected and weakly informative.

**Error caught by adversarial review.** The first run (`*_BUGGY_t719.*`, kept for the record) used the
wrong epoch (19:19 instead of 00:19) for the arc geometry. All candidate sources were then pinned at the
search-box edge (80.0°E), which produced a spurious "p = 0.004" for COCO+AIS+DGAR. The check of station
geometry exposed the error, and an assertion now guards it. This shows why every candidate must go
through geometry review before interpretation.
