# Round 3 report (2026-12-21)

The sections are ordered as requested: new empirical findings, then modelling improvements, then negative results.
Labels: **established** means reproduced from primary data with controls. **Candidate** means unvalidated. **Model** means assumption-dependent.

## 1. New empirical findings
- **F15 OLS timing resolved (established, E14).** F15 SSM/I scan ephemeris from the CSU FCDR on AWS, cross-checked with a new lunar-illuminance clock (blind-validated on 25 orbits, −108…+37 s), shows that orbit F15201403072006 scanned 100% of the posterior at 20:29–20:36 UTC.
- **New NOAA-18 AVHRR epoch (established, E14).** It imaged 36% of the posterior at 20:45–20:50 UTC (BoM/IMOS L3U on NCI). The round-2 coverage figure was wrong.
- **The pixels at both new epochs were examined (E14).** There is no candidate. The tests had no power at the expected contrail strength, so the null excludes nothing.
- **Measured airliner detectability (established, E15; 2,611 ADS-B-matched aircraft, 2024–25).**
  - VIIRS DNB detects B777s 29% of the time and all airliners 9.3%; the false-positive rate is 0.4–1.1%.
  - Contrails are detected about 0%, in VIIRS I5, at OLS resolution, and in F16 OLS directly.
  - The parallax shift is confirmed empirically (slope 1.005, away from the satellite).
  - P(detectable) at the candidate's geometry and brightness is 26.5% [20.6, 32.3].
  - The likelihood ratio that the route passed through the pixel is 1.02–2.41, and P(light is MH370) is about 8–53% in the central cases.
  - The 2014 same-night airliner controls gave 0/7 detections, consistent with these rates.
- **The 01:33 UTC hydroacoustic event is re-located to the Carlsberg Ridge** (~3.5N 66.8E; origin ~00:22). It is not MH370 (E20).
- **New data sources:** the NCEP GDAS GTS observation dumps for 7–8 Mar 2014 (ship, AMDAR/ACARS and radiosonde reports) and IMOS Portland logger 3274 (E17).
- **Measured upper-air humidity** confirms that persistent contrails were impossible on the tropical and subtropical route (E17).
- **The observation gap was not rare (E18, pre-registered).** In every class and against every null it falls in the ordinary band (p 0.11–0.73). The longest imager gap is 97 min. For night-light imaging, MH370 was unusually *well* placed (p 0.96).

## 2. Modelling improvements
- **The engine** (mh370engine) is integrated end to end: physics, evidence registry (91 observations), observation models, the SMC/PT/feasibility solvers, contradiction analysis, the runtime and the map UI.
  - A fresh clone bootstraps 2.8 GB of public data and runs.
  - 127 tests pass.
  - **Limitation:** the preset-B replicas do not yet meet the convergence thresholds. This work is in progress.
- **Contradictions (E21).** Fuel × SATCOM and coverage × SATCOM are marginal conflicts at 3σ. Minimal resolutions are:
  - PDA −0.3% or FOB +500 kg;
  - a ~5–6° course change at 20:50–21:08;
  - a sonar miss of 7.5%;
  - a ~100 NM piloted glide.

  The end band 35.6–38.6S, 89–93E is robust to every on/off combination that keeps both BTO and BFO. Fuel-feasible altitudes are FL371–403.
- **The DMSP OLS pipeline (mh370ols, E16)** is ready for the NOAA files and pre-registered. Subset VR1 (the VIIRS-route family) was registered before the data arrived:
  - F16 22:26: 22.3–23.2S, 90.7–91.6E;
  - F17 23:24: 29.8–30.9S, 89.6–90.9E.
- **The end-of-flight distance** was retuned to SIR 2018 / ATSB 2015 (median ~12 NM).

## 3. Negative results
- **Extended seismic T-phase stack (24 stations, E19):** p = 0.72. The threshold is 29–76 dB above expected MH370 levels, so no latitude is excluded.
- **Portland hydroacoustic blind search (E17):** p = 1.0, but too insensitive to exclude anything.
- **Ship witnesses (E17):** none within 100 km of any posterior position.
- **DART, GNSS-TEC and Cocos engine-noise screens:** ruled out by the numbers.
- **OHASISBIO and AAD (E20):** no anonymous raw 2014 waveforms.

## Outstanding access (user decisions)
- An NASA Earthdata token for the VIIRS/MODIS originals.
- Raw 2014 OHASISBIO recordings (request to IUEM Brest). These are projected 4–14 dB better than Perth Canyon over 33–40S.
- CTBTO vDEC (IMS HA01/HA08).
- NOAA-18 HRPT L1B for 20:43–21:00 (BoM/IMOS or NOAA CLASS).
- The NOAA NCEI F16/F17 OLS request is pending. Fine (0.55 km) thermal data would be needed for it to be informative.
