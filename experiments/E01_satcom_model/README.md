# E01 — Independent reconstruction and validation of the Inmarsat BTO/BFO model

**Goal.** Build an independent forward model of the burst timing offset (BTO) and burst frequency offset
(BFO), and validate it on data with known aircraft positions before using it on the unknown flight.

**Inputs.**
- SU log (Inmarsat, released by Malaysia, May 2014), CSV transcription by BigDataMalaysia
  (`data/raw/inmarsat_*_BigDataMalaysia.csv`, commit 358bdd5).
- ATSB *Definition of Underwater Search Areas* (June 2014) Table 4 satellite ECEF state vectors and
  δf_sat+δf_AFC terms (transcription by D. Sladen; `data/raw/inmarsat3f1/`).
- Space-Track TLE for Inmarsat-3F1 (23839), epoch 2014-03-07 23:13 UTC (`data/raw/tle/`).
- ADS-B (Flightradar24 consolidated, Sladen compilation) 16:42–17:21 UTC (`data/raw/adsb/`).

**Code.** `src/satcom.py` (model), `src/data_io.py` (loaders), `ephem_check.py`, `calibrate.py`.

## Results

1. **Ephemeris cross-check** (`ephem_check.py`). SGP4 propagation of the TLE vs. the ATSB table:
   position difference 2.2–4.2 km, velocity difference 0.15–0.29 m/s at all 11 epochs (16:30–00:20).
   A 0.3 m/s velocity error maps to ≤ 0.3 Hz (L-band) + ≤ 0.4 Hz (C-band) in BFO; 4 km to ≤ 27 µs worst-case
   in BTO (mostly common-mode, absorbed by bias). → ATSB ephemeris independently confirmed.
2. **BTO bias** at KLIA gate (53 R-channel bursts 16:00–16:30): **−495,659 µs** (sd 30 µs) vs ATSB
   −495,679 µs. In-flight check (22 R1200 bursts 16:42–17:07 against ADS-B): mean residual −21 µs,
   sd 19 µs with our bias, i.e. in-flight data prefer −495,680 µs. We adopt the ATSB value.
3. **BFO bias** (stationary at gate, 16:27–16:30): **149.6 Hz** vs ATSB 150 Hz.
4. **In-flight BFO validation** (same 22 bursts): cruise (17:06–17:07, FL350) residuals −1.1 to +1.7 Hz;
   climb-phase residuals −6 to −20 Hz, attributable to unmodelled vertical speed and acceleration (the
   model uses a nominal climb rate). Model sign conventions confirmed (a sign error in the AES
   compensation term produced 300–900 Hz residuals and was corrected).

**Status: reproduced (positive control passed).** The model reproduces the ATSB calibration constants
and in-flight BTO/BFO measurements within the published noise (BTO σ≈29 µs, BFO σ≈4–7 Hz).

**Log-on message corrections used downstream** (from DSTG 2016 §5.2 and Table 10.1): R600 log-on
requests (18:25:27, 00:19:29) carry an extra ≈ +4,600 µs offset (σ 62 µs); "anomalous" R1200 log-on
acknowledgements (18:25:34, 00:19:37) are corrected by N×7,820 µs (σ 43 µs):
00:19:29 → 18,400 µs; 00:19:37 → 18,380 µs; 18:25:27 → 12,520 µs; 18:25:34 → 12,600 µs.
