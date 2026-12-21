# E20: Hydroacoustic search in non-IMOS archives (OHASISBIO / SEANOE; AAD IWC-SORP)

**Status: DATA-BLOCKED. No blind search was possible. No location is excluded.**
Both archives are now reachable, but neither serves 2014 waveforms anonymously:
- OHASISBIO raw recordings are not on SEANOE at all. Only derived products are (whale-call detections, daily noise).
- The AAD Kerguelen2014 and Casey2014 recordings are public (CC-BY) and recorded continuously through 8 Mar 00–03 UTC. Their
  download, however, requires submitting an e-mail address to the AAD download service, and the direct file host is blocked by the proxy.

What was done instead:
1. A full inventory.
2. Bathymetry-aware SOFAR geometry for every recorder.
3. A frozen, conditional pre-registration (`FREEZE.md`).
4. A projected sensitivity table showing what these data would test if released.
5. An arrival-time location of the 01:33 event, with predicted OHASISBIO arrival times that would test it.

Catalog H083 and H101 (OHASISBIO) remain untested.

## 1. Inventory (`inventory.py`, `inventory_meta.json`, `aad_listing_20140307_08.csv`)
| recorder | network | recording 8 Mar 00–03 UTC? | evidence | position (grade) | depth | fs / format | licence | anonymous download? |
|---|---|---|---|---|---|---|---|---|
| MAD | OHASISBIO | **yes** | Z-call detections 00:10–02:46 on 8 Mar; daily noise present | 26.084 S 58.140 E (B) | 1260 m (SOFAR) | 240 Hz (literature, unverified) | raw: not published | **no**: raw not on SEANOE |
| S-SEIR | OHASISBIO | **yes** | Z-calls 00:01–02:08; noise present | 33.514 S 70.867 E (B) | 1210 m | same | same | no |
| SW-AMS | OHASISBIO | **yes** | Z-calls 00:28–02:57; noise present | 42.989 S 74.850 E (B) | 1160 m | same | same | no |
| WKER | OHASISBIO | **yes** | Z-calls every hour; noise present | 46.602 S 60.547 E (B) | 980 m | same | same | no |
| NCRO | OHASISBIO | **yes** | Z-call 00:36; noise present | **unknown** (proxy 38.55 S 52.88 E, D) | ? | same | same | no |
| NEAMS | OHASISBIO | **no** | no 2014 data in any product | (2017: 31.575 S 83.241 E) | – | – | – | – |
| RAMA | OHASISBIO | **no** | products cover 2012–13 only | – | – | – | – | – |
| Kerguelen2014 (MAR 201) | AAD / IWC-SORP | **yes**, continuous | files `201_2014-03-08_00-00-00.wav` … `_03-00-00.wav` (86.4 MB/h); deployed 2014-02-10 00:18, ended 2015-04-21 | proxy 62.6 S 81.26 E (C) | near-bottom | 12 kHz, 16-bit WAV, hourly files; 897 GB / 10,445 WAV | CC-BY 4.0, doi:10.26179/fhsv-ft93 | **no**: e-mail form; file host blocked |
| Casey2014 (MAR 200) | AAD / IWC-SORP | **yes**, continuous | files `200_2014-03-08_00…03-00-00.wav`; deployed 2013-12-25, ended 2014-12-12 | proxy 63.8 S 111.75 E (C) | near-bottom | same; 729 GB / 8,471 WAV | same | **no** |
| BlueFinLibrary subsets | AAD | Kerguelen/Casey subsamples **do not** include 8 Mar 00–03 (nearest: Kerguelen 8 Mar 19:00, Casey 06:00). Elephant Island 2014 (AWI, 250 Hz) does cover 8 Mar 00–03, but it lies in the Atlantic sector (> 9,000 km) and is useless here | – | – | – | 250 Hz WAV | CC-BY, doi:10.26179/5e6056035c01b | same e-mail form |

Position sources:
- OHASISBIO: the 2016–18 "Network_Geometry" files in SEANOE doi:10.17882/101039 (same named sites, redeployed yearly). The 2014
  positions themselves are not in any open file found.
- AAD: the 2014 positions are not in the open metadata. The record says the sites "correspond to AAS 2683 sites", whose
  2004–06 records give the proxies used here.

Recording status of the OHASISBIO stations comes from SEANOE doi:10.17882/46124 (Z-call detection times) and 10.17882/51007 (daily noise).

Downloaded vs examined:
- **Downloaded and examined:** SEANOE 46124 (12.7 MB zip), 51007 (0.3 MB zip + PDF) and 101039 (5.2 MB zip + docx); AAD metadata JSON and
  object listings; Terrarium bathymetry tiles (81 × zoom 5). All are in `data/cache/{seanoe,e20}`, not committed.
- **Not downloaded:** any WAV from AAD and any OHASISBIO raw file.

## 2. Geometry (`geometry.py` → `geometry_paths.csv`, `geometry_summary.json`, `tdoa_arc.csv`)
- **Arc.** The 7th arc from the E01 BTO model (`arc45.py`) matches the E06 arc exactly on common latitudes. **It does not reach 45 S.** Its
  southernmost point is ≈ 43.8 S near 66–67 E; further south the minimum BTO exceeds 18,400 µs. The arc used here runs 43.75–20 S.
- **Bathymetry.** GEBCO is blocked. We used Tilezen "terrarium" tiles on AWS (`s3://elevation-tiles-prod`, ETOPO1-class at zoom 5,
  about 4 km; `fetch_bathy.py`). Sanity checks: Broken Ridge crest −1580 m, Wharton Basin −5950 m, Kerguelen and Heard land.
- **Path classes.** A crest shallower than the climatological SOFAR axis over ≥ 20 km counts as blocked; a crest within 800 m below the axis counts as partial.

Per-latitude classes, 0.25° steps (`geometry_paths.csv`):

| receiver | open | partial (5–15 dB) | blocked / land | range km |
|---|---|---|---|---|
| S-SEIR | 43.75–41.5, 39.25–32.0, 23.0–20.0 S | 41.25–39.5 S (St Paul–Amsterdam Plateau) | mixed blocked and partial 31.75–23.25 S (Broken Ridge) | 1,084–3,638 |
| MAD | 43.75–41.5, 39.25–32.0 S (a few partial), 27.25–26.0 S | 41.25–39.5 S (one blocked, one land cell) | 31.75–27.5 S mixed blocked/partial; partial 25.75–22 S | 2,108–4,766 |
| SW-AMS | 43.75–31.75 S | 31.5–20 S except blocked cells | 29.75–28.0 and 21.75–20.5 S | 32–3,762 |
| WKER | 43.75–31.75 S | 31.5–20 S except blocked cells | 30–28.5 and 23.0–22.25 S | 571–4,946 |
| NCRO (proxy position) | 43.75–38.5 S | mixed | many cells 37.25–23.75 S | 1,284–5,333 |
| Kerguelen2014 | 42.25–31.75, 27.75–21 S | 31.5–28 S | 43.75–43.0 S (Kerguelen–Heard) | 2,232–5,058 |
| Casey2014 | almost all | 31.5–30.25, 27–26.75 S | land cells at 43.75, 40.75, 38.5 S | 3,199–4,901 |

- **Arrival windows.** Impact first arrival at S-SEIR is 00:35–00:59 for 40–33 S; the last implosion arrival is ≤ 03:10 at all
  OHASISBIO sites (full list in `geometry_paths.csv`).
- **TDOA signature (`tdoa_arc.csv`).** For any 7th-arc source, **S-SEIR leads MAD by 615–997 s**, and SW-AMS leads S-SEIR for arc points south of ~26.5 S
  (by up to 714 s). A source to the NW (Carlsberg/Central Indian Ridge) or W (SW Indian Ridge) reverses the MAD/S-SEIR order.
  This is the same kind of discriminant E06 used with Perth Canyon and Kimberley.

## 3. Pre-registration and sensitivity
- `FREEZE.md` freezes detector, bands, windows, null shifts, decision rules and positive controls, for use if the data are released.
  No target-window waveform exists here, so there is no unblinding.
- **Projected** sensitivity (`sensitivity.py`, `sensitivity_projected.csv`; not measured, since no injection test is possible without data):
  - Method: E06 source models and TL, the path-class losses above, and the 8 Mar daily noise PSD → SEL50_proj.
    SEL50_proj = MAD 104, S-SEIR 113, SW-AMS 115, WKER 116, NCRO 114 dB re 1 µPa²s. AAD sites: placeholder 110.
  - Central-case implosion (0.3 m³ at 1000 m): at or above SEL50_proj at MAD, S-SEIR and SW-AMS for 43.75–33 S (+0 to +14 dB), except about −3 dB on the partial paths at 41–39.5 S.
  - High-case impact: +4 to +24 dB above SEL50_proj at those three sites for 43.75–32 S.
  - Central impact: still −1 to −18 dB.
  - North of 31 S, Broken Ridge blocks or attenuates most OHASISBIO paths.
  - The AAD MARs are 17–50 dB short for central cases and short even for high cases (−1 to −28 dB). Their main extra loss, the polar transition, is an estimate.
  - Comparison with E06: OHASISBIO S-SEIR and SW-AMS would be **≈ 4–14 dB more effective than Perth Canyon** over the E10 posterior core (33–40 S),
    because they are SOFAR-axis moorings closer to the arc with no shelf loss.
  - The 2014 OHASISBIO recordings are therefore the most informative unexamined hydroacoustic data for the posterior core.
- **Measured sensitivity: none.**

## 4. Cheap first look at the open products (`firstlook.py`, `firstlook.json`)
- **Daily noise on 8 Mar** (10–13 and 30–33 Hz): z = −1.1 … +0.9 against ±10 days at all five stations, i.e. no anomaly. This product
  could reveal only a transient with in-band SEL ≳ 129–144 dB re 1 µPa²s (it would need to double the daily energy), far above any
  MH370 scenario. **Uninformative by construction.**
- **Z-call detections 00–03 UTC 8 Mar:** MAD 13, S-SEIR 4, SW-AMS 3, NCRO 1, WKER 81. Control mean, same hours, 1–15 Mar:
  10.8, 12.0, 3.8, 8.7 and 27.7 (WKER range 12–54). WKER is high, but it belongs to an Antarctic blue whale episode that started on 7 Mar
  (744 detections that day). The detections are spread evenly from 00:00, i.e. before any possible arc arrival (≥ 00:26).
  These records mainly prove that the recorders were running.
- No open OHASISBIO T-phase or event catalogue covers March 2014. The SEANOE catalogues cover 2016–18 (SWIR), 2020 (Mayotte) and
  2024 (SEIR). The IMS-based catalogue 10.17882/118701 covers 2020–23.

## 5. The ~01:33 event (`event0133_locate.py`, `event0133_locate.json`, `event0133_predictions.csv`)
- **Inputs.** E06 onsets at Perth Canyon 3315 (01:33:39.7) and Kimberley 3250 (01:32:48.0); Curtin's HA01 − PC = +66 ± 4 s (secondary).
- **Location.** A grid search gives a unique arrival-time location at **≈ 3.5 N, 66.8 E** (Δχ² < 2.3 region 0.4–6.9 N, 61–72 E).
  Adding the HA01 bearing gives ≈ 3.0 N, 67.6 E.
- **Bearing check.** The TDOA-only solution lies at 300.8° from HA01, within 1° of Curtin's independent 301.6° bearing.
- **Origin.** About 00:21–00:23 UTC, near the Carlsberg Ridge. This is consistent with E06 and Curtin.
- **Not MH370.** The location is more than 2,500 km from any 7th-arc point. The near-coincidence of the origin time with the end of flight is
  only that, because no aircraft position on the 7th arc can be within 2,500 km of 3 N.
- **Test with OHASISBIO.** None of these recorders' 2014 data could be examined. The predicted arrivals are MAD 01:00:39,
  S-SEIR 01:08:21, SW-AMS 01:20:37 and WKER 01:25:02, all on open paths. This test would confirm the location, or refute it in favour of the
  arc-26.75 S alternative (S-SEIR and SW-AMS at ~01:50).

## Blocked or not done
- **AAD WAV download.** `data.aad.gov.au/eds/api/dataset/<uuid>/download` returns `showEmailForm: true`. The link is issued only after an
  e-mail address is POSTed. This was not done: no requests are submitted and no personal data are sent.
  Direct host `public.services.aad.gov.au`: **blocked** (proxy connect_rejected). S3 bucket `aadc-datasets`: AccessDenied (private).
- **OHASISBIO raw 2014 data:** not published on SEANOE. Access is via the PI (LGO/IUEM Brest) on request; no request was made.
- **Hosts blocked:** `campagnes.flotteoceanographique.fr` (OHA-SIS-BIO cruise and observatory DOIs, where the 2014 mooring positions would be),
  `api.datacite.org`, `journals.plos.org`, `www.nature.com`.
- **No IMS HA01/HA08** (unchanged; see E17).

## Files
Code: `inventory.py`, `fetch_bathy.py`, `arc45.py`, `common20.py`, `geometry.py`, `event0133_locate.py`, `firstlook.py`, `sensitivity.py`.
Outputs: `arc_7th_45.csv`, `geometry_paths.csv`, `geometry_summary.json`, `tdoa_arc.csv`, `event0133_*.{json,csv,log}`,
`firstlook.{json,log}`, `sensitivity_projected.csv`, `sel50_projected.json`, `inventory_meta.json`, `aad_listing_20140307_08.csv`.
Cite: Leroy et al. SEANOE doi:10.17882/46124 and 10.17882/51007 (CC-BY-NC); Ingale, Bazin & Royer doi:10.17882/101039 (CC-BY-NC);
Miller, Milnes & Whiteside, AADC doi:10.26179/fhsv-ft93 (CC-BY; IWC-SORP acknowledgement required).
