# E19: Extended seismic T-phase search for the impact and sinking of 9M-MRO (8 March 2014, 00:15–02:30 UTC)

Round 3, workstream F. BACKLOG B13; catalog H084, H098 and H100 (E17 shortlist #1). This extends E04 and E04b with new stations,
the sinking window, positive controls and a sensitivity measured in physical units.

**Status: NEGATIVE (pre-registered, `FREEZE.md`; hashes verified with `sha256sum -c FREEZE.sha256` before unblinding at
09:25 UTC). The result is sensitivity-limited and excludes no location.**

## Result
| test (PRIMARY, 16 stations, 3–8 Hz) | observed S | null q50 / q99 / q99.5 (1,000 shifts) | p |
|---|---|---|---|
| S_IMPACT, origin 00:19:30–00:40:00 | 25.4 (39.0 S, 00:27:10) | 27.8 / 66.0 / 73.8 | 0.58 |
| S_SINKING, origin 00:20:00–01:40:00 | 25.4 (same cell) | 41.4 / 73.8 / 73.8 | 0.85 |
| **primary (min-p, look-elsewhere corrected)** | | | **0.72** |
| SECONDARY (24 stations; exploratory) | 42.8 (34.0 S) | | 0.55 |
| PRIMARY, 1.5–4.5 Hz (exploratory) | 26.5 (36.25 S) | | 0.56 |

The observed maximum lies **below the median** of the null. Nothing in 00:15–02:30 UTC stands out from the day's
background at any 7th-arc point from 42 S to 20 S (`blind_unblind.json`, `fig_target.png`). The null is heavy-tailed
(q50 28, q99 66) because teleseisms and regional earthquakes raise many stations at once. That is the honest background
for an envelope stack.

## Sensitivity by latitude (`inject.py`, `thresholds_by_lat.csv`, `fig_sensitivity.png`)
The quantities are energy source levels (ESL, dB re 1 µPa²·s·m², the E06/E17 scale) for 50 % and 90 % detection by the frozen
stack at p < 0.005 per test. They come from 4,032 injections on a 10-dB grid, so each value is uncertain by ±5 dB from the grid alone.

| arc lat | 42 | 40 | 38 | 36 | 34 | 32 | 30 | 28 | 26 | 24 | 22 | 20 S |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| impact ESL50 / ESL90 | 260/270 | 260/270 | 260/270 | 260/270 | 260/260 | 280/280 | 280/280 | 270/270 | 270/270 | 260/260 | 260/270 | 270/280 |
| sinking ESL50 / ESL90 | 270/270 | 260/270 | 260/270 | 260/270 | 260/270 | 280/280 | 280/280 | 270/270 | 270/270 | 260/260 | 260/270 | 270/270 |

MH370 scenarios from E06 `physics.scenario_sel()`, unchanged:
* Impact: 180 / **204** / 226 dB (low / **central** / high).
* Implosion: 197 / **215** / 231 dB.

**Shortfall.** The impact central case falls 56–76 dB short and the high case 34–54 dB short. The implosion central case falls
45–65 dB short and the high case 29–49 dB short. The weakest point is 30–32 S, where the Broken Ridge blockage from E06 applies.

**Equivalent magnitude.** The positive-control anchor is a Mw 4.90 ridge earthquake with an estimated ESL of 263 dB.
Assuming T-phase energy scales with moment (15 dB per magnitude unit), the network's 50 % threshold corresponds to ridge
earthquakes of Mw ≈ 4.7–6.0. The MH370 scenarios correspond to Mw ≈ 1.0 (impact, central) to 2.8 (implosion, high). That range
matches the independent catalog estimate in H084 (0.5–1.8). **No latitude is excluded.** The pre-registered exclusion rule
(ESL90 below the central scenario) fails everywhere, by more than 40 dB.

### How the physical scale was obtained (estimates labelled)
1. **Positive controls** (`controls.py`, `controls_run.py`, `controls_results.csv`, `fig_control_*.png`). The 14 GCMT events
   selected by rule (depth ≤ 35 km, 50–3 S, 55–120 E, Feb–Apr 2014, Mw 4.76–5.45) were run through the same band, STA/LTA and
   window rule. On open-path pairs at ≥ 500 km, 23 of 224 station-event pairs exceed the station's 99 % window level; 18 also
   have z ≥ 3.
   * Three of the 18 are PAF windows saturated by the 15 Mar Kerguelen swarm and are excluded from calibration.
   * The 31 Mar 2014 SE Indian Ridge Mw 4.89 event at 41.5 S 84.5 E sits next to the southern end of the arc. Its T-phase is
     visible by eye at CARL, RODM, MAW, COCO, DGAR and XMIS inside the predicted windows (`fig_control_20140331T0714.png`), but
     it is not significant at most stations. Mw ~4.9 is roughly the network's detection floor.
   * **Timing check, end to end:** envelope peak minus predicted onset has median +4.8 s and IQR −2 to +16 s on the detected
     pairs. The 1.48 km/s + 6 km/s land-leg model and every trace's time stamps are therefore consistent, which closes the E04
     timing-bug class of error.
2. **Acoustic anchor** (`imos_anchor.py`, `imos_anchor.csv`, `fig_imos_anchor.png`). Of the 7 control events with an IMOS Perth
   Canyon 3376 recording spanning the predicted onset, one is a clean T-phase: 2014-03-15 23:22, Mid-Indian Ridge, Mw 4.90,
   5,322 km. Its SEL (5–200 Hz) is 138.2 dB re 1 µPa²s. Adding the E06 TL (114.8 dB) and the E06 canyon site loss (10 dB) gives
   **ESL ≈ 263 dB (estimate, ±10–15 dB)**. Quality flags were assigned by eye before the number was used. The others are
   whale-, airgun- or ship-contaminated, or capture coda only.
3. **Station transfer** (`calibrate.py`, `station_transfer.csv`): D_k = received 3–8 Hz excess energy − (ESL_eq − TL − blockage).
   It was measured at 10 stations. For the 14 stations without a clean detection, an **upper limit** is used. That makes those
   stations look more sensitive than they are, which is the conservative direction for exclusion.
4. **Injection** in the 1-s power domain, checked against full waveform injection (`inject_check.py`, `inject_check.csv`:
   |Δ log STA/LTA| ≤ 0.12).

**Uncertainty.** The chain rests on one hydrophone anchor, the E06 TL and blockage model, the assumption of the same spectral
fraction in 3–8 Hz as in 5–200 Hz, the 15 dB/Mw scaling and upper-limit transfers. The combined uncertainty is plausibly
±15–20 dB. That does not close a gap of 29 dB or more.

## Station availability (`station_availability.csv`, `download_log*.csv`; all from `service.earthscope.org` FDSN, anonymous)
Requested: full days 7, 8 and 9 Mar 2014 plus 14 control windows per station.

**Returned and used.** 8 Mar coverage 00:00–03:00 is ≥ 98 % everywhere. Median 3–8 Hz noise (7 and 9 Mar) is given in nm/s.
* Tier A (PRIMARY):
  * II.COCO.10: 253 nm/s, surf-noisy.
  * AU.XMIS: 29.
  * G.AIS: 48.
  * **G.PAF: 3.5** (new; quietest island).
  * **G.CRZF.10: 74** (new; loc 00 gives HTTP 204, loc 10 is served).
  * G.RODM: 58.
  * AU.GIRL: 4.5.
  * **AU.MTKN: 214**, **AU.CARL: 1,311** (urban Perth), **S1.AUMAZ: 54**, **AU.MUN: 4.3** (new).
  * S1.AUBUS HHZ: 148 (78 short gaps/day).
  * **AU.RKGY: 2.8** (new).
  * S1.AUALB HHZ: 431.
  * **GE.UGM: 11** (new; the only GE station EarthScope serves).
  * **II.KAPI: 12** (new).
* Tier B (SECONDARY):
  * **II.DGAR: 118** (full day, new versus E04's 2-h mirror).
  * G.RER: 6.8.
  * **AU.MAW: 6.9**, **IU.CASY: 4.9** (new).
  * **II.PALK.10: 5.8** (new; loc 00 has no 8 Mar data, HTTP 204).
  * **II.MSEY: 3.9**, **IN.MNC: 40** (new).
  * **IU.NWAO: 2.7** (new).

**Requested, HTTP 204 (no data) at EarthScope.** G.ROCAM, G.DRV, MR.MRIV, PS.KSI, S1.AUCAR (no March data; 3 later control
windows only), and every GE station except UGM (CISI, SMRI, JAGI, MNAI, MMRI, SOEI, LHMI, GSI, KAAM, HMDM). EarthScope lists
these stations' metadata (including responses) but does not hold their waveforms. They live at GEOFON (GE) and IPGP/RESIF (G).
Those hosts are blocked here.

**Screened out by geometry** (`geometry.py`, `geometry_stations.csv`). The MY network and Singapore paths cross Sumatra or the
Malay Peninsula. Inland or Northern Territory stations either have no open path or lie more than 150 km from the coast.
AU.XMI is a second Christmas I. sensor (served, not used; redundant with XMIS).

## Blocked hosts (proxy connect_rejected, HTTP 403; one probe each, 2026-12-21)
`geofon.gfz-potsdam.de` (GEOFON FDSN, holds GE waveforms), `earthquake.usgs.gov` (event catalog), `www.isc.ac.uk` (ISC
catalog), `www.seismicportal.eu` (EMSC). `service.earthscope.org/fdsnws/event` returns HTTP 404 (retired). `ws.resif.fr` and
`ws.ipgp.fr` (RESIF/GEOSCOPE) and `auspass.edu.au` are already logged as blocked and were not re-probed. The earthquake
catalog was therefore taken from the Global CMT monthly NDK files mirrored in the `kasra-hosseini/obspyDMT` GitHub repository
(`raw.githubusercontent.com`; SHA-256 values in the registry).

## Post-unblinding, descriptive only (`posthoc.py`, `posthoc.log`, `event0133_seismic.py`, `fig_0133_seismic.png`)
* Per-station maxima over the full grid lie inside each station's own null, with one exception. S1.AUALB alone has its maximum
  (STA/LTA 9.1 at 01:37:00) above its own 300-shift null (p ≈ 0.003). That gives ~0.05 after 16 stations. It is an impulsive
  transient lasting under 5 s with no counterpart at RKGY (80 km away, STA/LTA 1.2) or MUN. It is a local/cultural transient,
  not a T-phase.
* **The E06 01:33 UTC hydroacoustic event.** In the same minutes, S1.AUBUS shows a ~10-dB emergent rise peaking at 01:34:53, and
  CARL/AUMAZ show small arrivals at 01:34:09–01:34:17. That is 30–70 s after the Perth Canyon 3315 peak (01:33:43). The timing
  is consistent with the E06 arrival reaching the Perth coast, but the amplitudes (STA/LTA 2.9–7.5) are within the
  same-clock-hour range on 7 and 9 Mar. This is **not a detection** and adds no location constraint. A dedicated TDOA test would
  need to be pre-registered.

## Limitations
* Envelope stacking cannot recover sub-noise T-phases. Coherent beamforming is impossible with stations thousands of km apart.
* The bathymetric blockage model (E06 boxes) covers only WA-bound paths. Ninetyeast Ridge, Kerguelen Plateau and Mascarene
  Plateau blockage is not modelled, so the sensitivity is optimistic for COCO/XMIS (20–30 S), PAF and RODM.
* The Indonesian south-coast stations, which would best cover 20–30 S, are GEOFON-only (blocked). Only UGM is available.
* Equivalent-magnitude values assume a 15 dB/Mw T-phase energy scaling (estimate).

## Files
Code: `stations.py`, `geometry.py`, `controls.py`, `download.py`, `qc.py`, `e19lib.py`, `prep.py`, `controls_run.py`,
`fig_controls.py`, `imos_anchor.py`, `calibrate.py`, `stack.py`, `blind.py`, `inject.py`, `inject_check.py`, `fig_sensitivity.py`,
`posthoc.py`, `event0133_seismic.py`.
Outputs: `FREEZE.md`, `FREEZE.sha256`, `stations_query.txt`, `geometry_stations.csv`, `geometry_paths.npz`, `arc_7th_20_42.csv`,
`tt_table.npz`, `download_log*.csv`, `station_availability.csv`, `controls_results.csv`, `controls_transfer_detail.csv`,
`imos_anchor.csv`, `station_transfer.csv`, `blind_null.json`, `blind_unblind.json`, `target_stack_*.npz`, `injection_results.csv`,
`thresholds_by_lat.csv`, `inject_check.csv`, `posthoc.log`, `event0133_seismic.csv`, figures `fig_*.png`.
Waveforms: `data/cache/seismic_e19/{wf,ctl,resp,series,catalog}/` (721 MB, not committed; re-fetch with `download.py`).
IMOS control files: `data/cache/imos/raw/3376_e19/`.
