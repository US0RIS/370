# E19 pre-registration (FREEZE), 2026-12-21

Written **before** any statistic was computed on the 8 March 2014 target window (00:00–03:00 UTC). Up to this point the 8 March
records were used only for sample coverage (`qc.py`: fraction of samples present). Every noise statistic, every standardisation
and every positive control used 7 and 9 March or the control-event windows (Feb–Apr 2014).

## Question
Did any island or coastal seismometer within reach of the 7th arc (20–42 S) record a T-phase from (a) the surface impact
(origin 00:19:30–00:40:00 UTC) or (b) a sinking/implosion transient (origin 00:20:00–01:40:00 UTC) of 9M-MRO on 8 March 2014,
and what source level could the network have detected, as a function of latitude?

## Phases and travel times
* T-phase: sound in the SOFAR channel converts to seismic waves at the island or continental slope. Direct P from a surface
  impact or a mid-water implosion is not expected to be observable at these ranges and is not searched.
* Travel time TT = (great-circle range − land leg)/1.48 km/s + land leg/6.0 km/s. The land leg is the distance from the last
  ocean sample of the path to the station (Natural Earth 50 m land).
* Arc: BTO 18,400 µs at 00:19:37 UTC 8 Mar (E06 epoch), 42–20 S every 0.25° (89 points, `arc_7th_20_42.csv`). It is asserted
  equal to E06 `arc_7th.csv` within 0.01° where the two overlap (timing guard from the E04 lesson).
* A station/arc-point pair is used only if the land fraction of the path is below 2 %, excluding the last 150 km.

## Stations (fixed in `stations.py` from geometry alone, before any waveform was fetched)
PRIMARY = tier A with data (`station_availability.csv`): II.COCO.10, AU.XMIS, G.AIS, G.PAF, G.CRZF.10, G.RODM, AU.GIRL,
AU.MTKN, AU.CARL, S1.AUMAZ, AU.MUN, S1.AUBUS, AU.RKGY, S1.AUALB, GE.UGM, II.KAPI (16).
SECONDARY (exploratory) = PRIMARY + II.DGAR, G.RER, AU.MAW, IU.CASY, II.PALK.10, II.MSEY, IN.MNC, IU.NWAO.
Tier-A stations whose data EarthScope does not serve (HTTP 204): G.ROCAM, GE.GSI, S1.AUCAR, GE.CISI, GE.SMRI, GE.JAGI, GE.MNAI,
PS.KSI, GE.MMRI, GE.SOEI, GE.LHMI.

## Detector (`stack.py`)
* Vertical channel; band-pass 3–8 Hz (4-pole zero-phase Butterworth); 1-s mean power; trailing STA 20 s / LTA 300 s; log ratio.
* For each station k, arc point j and origin t0: x = max log STA/LTA in [t0+TT−TOL, t0+TT+TOL+40 s], TOL = 0.02·TT + 20 s.
* Standardise: z = (x − median)/(1.4826·MAD) of the same window-max statistic over all of 7 and 9 March. Clip at 0. Missing data give 0.
* Beam (delay-and-sum of standardised envelope maxima): S(j, t0) = Σ_k clip(z_kj(t0), 0).
* S_IMPACT = max over j and over t0 ∈ 00:19:30–00:40:00 (10 s steps). S_SINKING = max over j and over t0 ∈ 00:20:00–01:40:00.

## Null and significance (`blind.py`)
* Null: the identical whole-grid statistic at 1,000 random time offsets (seed 2026). Each offset places the entire shifted
  search span on 7 March, on 9 March, or on 8 March after 03:00 (no overlap with 8 March 00:00–03:00).
* p_impact and p_sinking are empirical. **Primary p** = min(p_impact, p_sinking), calibrated against the null distribution of
  the same min-p (look-elsewhere across both tests, all latitudes and all origin times). **Significance: primary p < 0.01.**
* Exploratory, not used for claims: the SECONDARY set and the 1.5–4.5 Hz band.

## Positive controls and sensitivity (run before unblinding)
* `controls_run.py`: T-phases of the 14 GCMT earthquakes selected by rule in `controls.py` (depth ≤ 35 km, 50–3 S, 55–120 E,
  Feb–Apr 2014). Gives detection z, timing residuals and received energies with the same band, STA/LTA and window rule.
* `imos_anchor.py`: the one control T-phase cleanly recorded by IMOS Perth Canyon 3376 (2014-03-15 23:22, Mid-Indian Ridge,
  Mw 4.90) gives an energy source level on the E06/E17 scale. `calibrate.py` turns the control energies into station transfer
  factors D_k.
* `inject.py`: synthetic T-phases with energy source level ESL are injected (power domain, random null offsets) at all open
  PRIMARY stations. Detection means the test statistic exceeds the null 99.5 % quantile. The output is ESL50 and ESL90 per arc
  latitude (42–20 S, every 2°) for each test. These are compared with the E06/E17 MH370 scenarios (impact 180/204/226,
  implosion 197/215/231 dB re 1 µPa²·s·m² for low/central/high).
* A latitude counts as **excluded** only if the null is not rejected and ESL90 at that latitude is below the central scenario
  level for that source type.

## Candidate handling (if primary p < 0.01)
Report the full statistics. Inspect the waveforms at every contributing station and check moveout consistency (per-station
arrival residuals < TOL). Then test against alternatives: (1) earthquakes, i.e. simultaneous P/S at inland stations (AU.MEEK,
AU.WRKA, AU.KMBL, AU.FORT) and the regional ridge-seismicity rate from the GCMT controls; (2) ice (Antarctic stations MAW/CASY
lead, 1–10 Hz harmonic tremor); (3) whales (tonal 15–30 Hz, repetitive); (4) airguns (10–15 s periodicity). Estimate the
false-positive rate from the null exceedance rate.

## Hashes of the frozen files (sha256)
```
29ae273baccb514e36b6921ca196c92b3840649498511deb0f70f188d2bb108c  e19lib.py
b20c486e772372f9c62651294f2587ebb77379d57c8ac4e19416fdf12d78f902  stations.py
fe066a9ae6f1d1ff6c0df4f5fe5e104533ca993b44f88c97a93907bfcde9fcc7  stack.py
22cfc1c41f04df827c84a0ec920e3317efd4a8319886d389cedcc15eda0ac096  blind.py
582c3749e0d5b65f23124db3ead55a847e8314eb1c71cecf4f8f0736d93fe359  inject.py
e24e042e5ffea23c619ec6d4a2eedfdb78bc7b7df31021f54b2802fcf251b417  calibrate.py
642bcf82be48dd76a5bfd58857e1b4bc4f61018367b42b75b542514b5bae9e37  station_transfer.csv
31a7871ca6b899faccb2860a6e477e40530c94e35581a14fde4abb973e820285  geometry_stations.csv
d1a823ec8cfe4b8ba271e495c05b87ce5f1c300f10603a0a06c4d57959aef313  tt_table.npz
aa6d8d867ec6f13fb5495bf53cfaea42ed57c7de07283fc4729ba99711cc6481  arc_7th_20_42.csv
```
