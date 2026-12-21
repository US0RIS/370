# E11: Unconventional evidence, round 2 (re-ranking + executed tests)

**Goal.** Find an *independent, empirically verifiable* geographic observation of MH370 after 18:22 UTC. The goal is
not another trajectory reconstruction. Mechanisms are re-ranked by (i) whether a detection would give an independent geographic constraint,
(ii) whether raw 2014 data exist and are archived (reachable now, or with a credential the user can get), and
(iii) the physics-based expected SNR. Everything below is reproducible from the scripts in the subfolders.
Times are UTC on 7–8 Mar 2014.

## Main new tool: TLE-free satellite coverage for 7–8 March 2014 (unblocks backlog B7)

Historical TLEs for weather and science satellites are still unavailable here (Space-Track, the gated Hugging Face mirror).
But the **IMERG V06 HQprecipSource / HQobservationTime** fields (public Pangeo zarr, registry D052) record, for
every 0.1° cell and half hour, which microwave sensor observed it and in which minute. Those swaths fix the orbits of
**TRMM (TMI), SNPP (ATMS), GCOM-W1 (AMSR2, the A-Train lead), DMSP F16–18 (SSMIS), NOAA-18/19 and MetOp-A/B (MHS)**.
For TRMM and SNPP an SGP4 orbit was fitted to the swath centre lines (RAAN, mean anomaly and mean motion free;
shape from an Oct-2013 TRMM 3LE or a generic SNPP shape):

* TRMM fit: altitude 401.6 km (nominal 402 km). Cross-track residual median 11 km. Along-track timing unbiased
  (IQR ±15 s per point from 1-min quantisation). The 61 s TMI forward-look lead is the main systematic, at ±10 s, or ±70 km along track.
* SNPP fit: cross-track residual median 6 km. **Positive control passed.** At 18:55:37, the time of the
  Ulich & Bodin DNB pixel (5.369°N 94.129°E), SNPP was at 6.39°N 99.73°E. The pixel lies 581 km from nadir at closest
  approach, inside the VIIRS swath. The granule is `VNP02DNB.A2014066.1854` (LAADS listing verified).

The aircraft envelope is tested in three nested forms (`spaceradar/envelope.py`):
* **A**: E02 posterior paths 19:41–00:19.
* **B**: straight connectors from the 18:22 radar fix to the A start points, direct or via the VIIRS pixel.
* **C**: a model-light "ring" envelope. These are all 0.25° points whose BTO is within 300 µs of the interpolated handshake BTO and that are reachable at ≤ 520 kt.

| platform / instrument (swath) | A: posterior mass imaged | when / where | B: 18:22–19:41 segment | C: any BTO-consistent point |
|---|---|---|---|---|
| **TRMM PR** (247 km) | **0.000** (closest nadir 2,505 km) | — | no (2,554 km) | only the **northern** branch, 22:48–22:56 over 8–22°N 97–101°E (5.6 km). Southern branch never closer than **1,165 km** |
| TRMM TMI / LIS (878 / 600 km) | 0.000 | — | no | northern branch only |
| **SNPP VIIRS** (3,040 km) | **0.000** (closest 1,975 km) | — | **yes, 18:49–19:10** (whole segment) | no southern point after 19:41 (≥ 1,986 km) |
| Aqua MODIS / CALIPSO (A-Train, from AMSR2 cells) | 0.000 | — | **yes, ~19:01–19:08** | northern only after 19:41 |
| **DMSP F16/17/18 (SSMIS; OLS co-mounted, 3,000 km)** | **≈1.00** | **22:22–22:27**, aircraft at 17–26°S 88–95°E (±1 min) | no | 22:12–23:28, 36°S–24°N |
| NOAA-18/19, MetOp-A/B (MHS; AVHRR wider) | 0.0002 | 22:33–22:39 | no | northern |
| Megha-Tropiques SAPHIR | 0.000 | — | no | northern |

Scripts: `spaceradar/imerg_swaths.py`, `passes.py`, `orbitfit.py`, `fit_trmm.py`, `fit_snpp.py`, `coverage.py`,
`cov_snpp.py`, `cov_southC.py`, `cellcov.py`, `dmsp_detail.py`. Outputs: `coverage_trmm.json`, `coverage_snpp.json`,
`coverage_ringC_south.json`, `cellcov_win180.json`. Caveat: IMERG keeps one sensor per cell per half hour, so
lower-priority sensors (MHS, ATMS) are under-counted. This does not affect TRMM or the DMSP result.

**Consequences (established, given the E02/BTO envelope):**
1. After 19:41, no VIIRS, MODIS, TRMM or CALIPSO observation of the aircraft's position exists. Every
   polar-orbiter "find the aircraft or its contrail after 19:41" idea that uses those instruments is closed by geometry.
   The only polar-orbiter imager that covered the post-19:41 posterior at night is **DMSP OLS, at ~22:24**.
2. The 18:22–19:41 segment was imaged twice, ~10 min apart: by **VIIRS** (18:49–19:10, incl. DNB) and by
   **Aqua MODIS** (~19:01–19:08). This is where the best remaining imagery test lies (F1).

## 1. Spaceborne radars as hard-target detectors (lead given by the coordinator). Verdict: closed

| sensor | operating 7–8 Mar? | sensitivity to a 777 | coverage | verdict |
|---|---|---|---|---|
| TRMM PR (13.8 GHz) | yes | min. detectable point target ≈ **225 m²** (17 dBZ in a 5 km × 250 m gate). Fuselage broadside 62 dBsm but within ±0.03° only; envelope ≥ 225 m² for γ < 0.28°. **P(detect \| in swath) ≈ 0.03** (`pr_link_budget.py`) | **none** on the southern route (above) | **Ruled out by coverage** |
| GPM DPR (Ku/Ka) | **no**: "DPR observation start" is orbit #144, **2014-03-08 21:54 UTC**, ~21.5 h after the flight ended (JAXA DPR L1 caveats note, read via a web-search snippet because jaxa.jp is blocked. Consistent with the orbit count from launch) | Ku min. ≈ 90 m² | — | **Ruled out (instrument off)** |
| CloudSat CPR (W) | daylight-only operations since 27 Oct 2011; payload off in eclipse | — | flight entirely at night | **Ruled out** |
| CALIPSO CALIOP | yes | saturating if hit | the A-Train crossed only the pre-19:41 segment (~19:05). A hit needs the 70 m footprint and the airframe to coincide within ~0.3 s: P ≲ 1e-4 | **Ruled out (probability)** |
| Jason-2 / SARAL / CryoSat-2 altimeters | yes | the tracking window is 40–240 m around the sea surface. The aircraft at 10.7 km echoes 71 µs early, outside the window. Aliasing into the window needs an altitude of c·PRI/2 ≈ 73–83 km | — | **Ruled out (physics)** |

No published case of an airliner seen in TRMM PR / GPM DPR data was found (web search), so no positive control exists
anyway. One residual: TRMM PR did overfly the **northern** BTO branch (Thailand/Myanmar, 22:48–22:56). A test of that
branch is pre-registered (FREEZE F3), but it is lowest priority because BFO and absent radar detections already exclude
the northern route.

## 2. Fallstreak hole / canal from the final descent (H188). Verdict: ruled out (ERA5-conditional)
ERA5 cloud liquid/ice, cloud fraction and T at 00:19 at every E02 end point (`fallstreak/prescreen.py`).
**P(supercooled-liquid layer, −38…−5 °C, clwc ≥ 1e-6) = 0.00.** The end region had only warm stratocumulus at
875–925 hPa (+7…+8 °C, cloud fraction up to 0.66) under a cloud-free column (cc = 0 above 850 hPa). An aircraft cannot
glaciate warm cloud. 1 % of the 25–42°S 80–100°E box had any SLW layer.

## 3. Contrail-based fixes (H005/H009/H008/H209). Narrowed to two windows
Contrail formation and persistence at each posterior sample's own FL (`dmsp_ols/contrail_along.py`, ERA5, eta 0.32):
* Posterior P(FL ≥ 380) = 0.29.
* At the DMSP pass (22:24): P(contrail forms) = **0.29**, P(persistent) = **0.000**.
* In the last hour 23:14–00:19: formation on 40 % of the path, persistence **0.000**. So no contrail band can have
  terminated on the 7th arc for sunrise geostationary imagery (H009, H008: ruled out, ERA5-conditional, since ERA5
  under-represents ISSRs).
* What remains is a **young, short-lived contrail** behind the aircraft, visible only in imagery taken within about a minute of the aircraft's
  passage. Two such windows exist: VIIRS/MODIS over the 18:22–19:41 segment (F1), and DMSP OLS TIR at 22:24 (F2).
  OLS SNR estimate: a 5–15 km × 50–100 m contrail of optical depth ~0.5 against the +8 °C Sc deck (ΔT ≈ 67 K) gives
  ~0.5–1.5 K in 2.7 km pixels vs ~0.5 K noise/quantisation. Integrated along the track, SNR ≈ 1–3.
  **P(detect) ≈ 0.29 × (0.1–0.3) ≈ 3–9 %**, for a timed fix at 22:24. The candidate is credible but data-blocked.
* OLS night-visible detection of the aircraft's lights: DNB SNR 0.3–2 (catalog H001) × (1/13 pixel-area dilution) ×
  (1/25–1/50 sensitivity) gives **SNR ≲ 0.01. Ruled out.**

## 4. Ship witnesses (H164). Verdict: negative
WOD 2014 XBT casts 6–10 Mar in 45°S–15°N 75–115°E (`ship_witness/wod_xbt.py`): one ship only (container ship
*Swan River Bridge*, line IX01), leaving Fremantle on 8 Mar. It came no closer than **≥ 800 km** to any end point. ICOADS is not on a reachable bucket.

## Re-ranked shortlist (independent geo constraint × raw data exists × reachable × SNR)

| # | mechanism | independent geo constraint? | raw data exists / archived? | reachable? | expected SNR | coverage probability | status |
|---|---|---|---|---|---|---|---|
| 1 | VIIRS 18:54 granule: DNB point source (pixel + whole envelope) **and I5 young-contrail test (F1)**, airliners in the same granules as controls | yes (position at 18:55) | yes: LAADS `VNP02DNB/VNP03DNB/VNP02IMG/VNP03IMG.A2014066.1848/.1854/.1900` (C5200, listing verified) | **free Earthdata token** | DNB lights 0.3–2. I5 contrail ≈ 10 K if FL ≥ ~385 (P≈0.3) | **1.0** for the 18:22–19:41 segment (established above) | ready; blocked on token |
| 2 | Aqua MODIS 19:00–19:10 thermal/BTD (second epoch ~10 min after VIIRS) | yes (position ~19:05) | yes: `MYD021KM/MYD03.A2014066.1855/.1900/.1905/.1910` (C61) | same token | contrail 1–3 K at 1 km if formed | 1.0 for the segment | ready; blocked on token |
| 3 | DMSP OLS TIR young contrail at 22:22–22:27 (F2) | yes (timed fix mid-corridor, 17–26°S) | OLS orbital archive at NOAA NCEI (retention believed complete for F16–F18; **unverified**) | no (ncei/ngdc hosts blocked; order process) | 1–3 along-track | **≈1.0** of posterior imaged | candidate; data-blocked |
| 4 | IMS HA01/HA08 continuous hydroacoustics (impact, implosion train) | yes (arrival time + azimuth) | yes (CTBTO IDC) | vDEC agreement (institutional) | E06: 50 % detection at SEL≈110 dB; HA01 has no duty cycle | continuous | request |
| 5 | Weather radars painting MH370, 18:22–19:41 (BMKG Banda Aceh/Sabang, TMD Phuket, IMD Port Blair) | yes (position + altitude) | retention of 2014 volume scans **unknown** | agency request | 20–27 dB | high for the segment | request |
| 6 | OHASISBIO moored hydrophones | yes | yes (IUEM/Brest) | request | as #4 | continuous | request |
| 7 | GES C/N0 & Rx power (H047) | heading, not position | yes (Inmarsat) | request | — | every handshake | request |
| 8 | Second-satellite L-band captures (H063) | yes (TDOA) | doubtful | operators | — | — | long shot |
| — | TRMM PR/TMI/LIS; GPM DPR; CloudSat; CALIOP; altimeters | — | — | — | — | 0 or instrument off | **ruled out (this round)** |
| — | fallstreak hole (H188); sunrise contrail band (H009/H008) | — | — | — | — | physically impossible per ERA5 | **ruled out (ERA5-conditional)** |
| — | VIIRS/MODIS/AVHRR anything after 19:41 | — | — | — | — | 0 (geometry) | **ruled out** |
| — | OLS night lights | — | — | — | ≲ 0.01 | ≈1.0 | **ruled out (SNR)** |
| — | XBT ship witnesses | — | — | — | — | nearest ≥ 800 km | **negative** |

## Classification
* **Established:** the TLE-free coverage table (the SNPP fit passes its positive control). TRMM PR/TMI never
  imaged any southern BTO-consistent position. VIIRS/MODIS/CALIPSO saw only the 18:22–19:41 segment. DMSP imaged ~all of
  the post-19:41 posterior at 22:22–22:27. GPM DPR was not yet observing. CloudSat was off at night.
* **Established, model-conditional (ERA5):** no supercooled cloud and no contrail persistence at the end; young
  contrails possible only if FL ≥ ~380.
* **Candidates (untested, data-blocked):** F1 (VIIRS I5 young contrail/DNB, 18:55), F2 (DMSP OLS TIR, 22:24).
* **Speculation:** whether NCEI still holds the full-resolution OLS TIR orbit for 7 Mar 2014; weather-radar retention.
* **Negative results:** spaceborne radar lead, fallstreak, sunrise contrail band, XBT ship witnesses.

## Adversarial notes
* The coverage verdicts depend on the envelope. Version C relaxes the E02 model (any BTO-consistent point reachable at
  ≤ 520 kt) and does not change the TRMM or VIIRS verdicts for the southern route.
* The orbit fits use 1-minute IMERG times. Along-track errors of ≤ 100 km are irrelevant next to the 1,000–2,500 km misses.
* The DMSP satellite identity (F16 vs F17 vs F18) is not resolved from IMERG. It must be confirmed from the OLS archive.
* The GPM DPR start time is a secondary citation (JAXA host blocked). The orbit-count check (≈142–144 orbits since the
  27 Feb 18:37 launch) agrees with it.

## Correction (Round 3, E14)
The NOAA/MetOp AVHRR coverage figure above (~0.0002) comes from IMERG microwave-sounder entries and is wrong for AVHRR imagery.
- BoM/IMOS GHRSST L3U HRPT passes (NCI THREDDS) show that NOAA-18 imaged 36% of the posterior weight at 20:45–20:50 UTC.
- F15 OLS imaged 100% at 20:29–20:36 UTC.
See `experiments/E14_imagery_exhaustion/README.md`.
