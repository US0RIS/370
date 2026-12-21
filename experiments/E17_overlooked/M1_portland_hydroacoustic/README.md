# E17 M1: IMOS Portland (PAPOR 3274), a third open hydroacoustic receiver: pre-registered blind impact/implosion search

**Status: NEGATIVE (pre-registered, FREEZE.md 08:13 UTC). The result is sensitivity-limited and does not exclude any location.**
Catalog H081, H097, H095, H105. Registry D055.

## Why this receiver
The IMOS metadata (`IMOS/ANMN/Acoustic/metadata/update.*.csv`) list five loggers running on 7–8 Mar 2014. E06 used four of them, or
three if the two Perth Canyon loggers are counted as one site. The **Portland, Victoria loggers 3274 and 3275** had never been used. Only 3274 has files in the
bucket. It sits at −38.537, 141.248, on the shelf in 159 m of water. Like the E06 loggers it records at 6 kHz, 307 s every 900 s, and its windows open at :00:01, :15:01, :30:01 and :45:01
on the instrument clock (`recordings.csv`).

## Geometry (`geometry.py`, `geometry.json`)
* The great-circle paths from the 7th arc at **31–41 S** reach Portland through deep water. They pass ≥ 1.5° south of Cape Leeuwin and well south of the
  Great Australian Bight shelf. Ranges are 4,068–5,014 km, so impact arrivals are expected between 01:05 and 01:37 UTC.
* From **≤ 29–30 S**, the path crosses SW Australia (9–34 % of the great circle over land). Those points cannot be tested from Portland.
  The same is true of every NW source, so the E06 01:33 event (Carlsberg Ridge, or the HA01-bearing arc point at 26.7 S) cannot be tested at Portland
  (7–15 % over land).
* Portland therefore complements Perth Canyon. Perth Canyon's paths from 33–38 S cross the Naturaliste Plateau region; Portland's do not.

## Expected levels (`p_physics.py`, `physics_table.csv`)
The E06 source models and transmission loss were used unchanged. Added: a shelf receiver-site loss of 10–30 dB and a path loss of 0–5 dB, both estimates.
| arc lat | range km | impact central | impact high | implosion central | implosion high |
|---|---|---|---|---|---|
| 41 S | 5014 | 68 | 90 | 79 | 95 |
| 37 S | 4459 | 70 | 92 | 82 | 98 |
| 33 S | 4158 | 72 | 94 | 83 | 99 |
| 31 S | 4068 | 72 | 94 | 83 | 99 |
(SEL 5–200 Hz, dB re 1 µPa²s)

## Measured sensitivity (`p_inject.py`, `injection_results.csv`, `thresholds.csv`)
The E06 waveforms were injected into 50 random control files and the full chain was re-run. **SEL50 = 110 dB (impulsive) / 113 dB (dispersed); SEL90 = 121 / 122 dB.**
The median 5–200 Hz background is 104 dB re 1 µPa, comparable to the E06 sites (101–104).
The central-case impact is therefore **~40 dB below** SEL50, and even the "high" scenario falls 16–23 dB short.

## Background (`background.log`)
Control nights (24.6 recorded hours): 85 `candidate` events, i.e. **1.63 /h at SNR ≥ 6 dB**, 0.61 /h at ≥ 9 dB and 0.16 /h at ≥ 12 dB. Airgun trains appeared on only one night (4 events).
Most detections are `tonal` (320; whales) or `lf_only`.

## Pre-registered result (`blind_null.log`, `blind_unblind.log`, `blind_unblind.json`)
| test | obs | null q50 / q95 (273 shifts) | p |
|---|---|---|---|
| S_I (impact), SNR ≥ 6 | 0 | 0 / 10.6 | 1.0 |
| S_M (implosion train), SNR ≥ 6 | 0 | 0.06 / 1.32 | 1.0 |
| S_I, S_M, SNR ≥ 9 | 0, 0 | — | 1.0 |

There was **no candidate-class event in any impact or implosion window for any arc point at 31–41 S.**
The fraction of each impact window that was recorded was 0.23–0.45 (one logger at 1/3 duty). The implosion windows were recorded ≥ 1,535 s each.

Post-unblinding listing (`blind_posthoc_listing.log`, descriptive): 32 events between 00:00 and 03:00, of which 6 are `candidate`. The strongest candidate,
01:00:48 at SNR 9.5, lies **before** the earliest impact window. For a source at 31–41 S it would require an origin at 00:12–00:22, which is ruled out
(the aircraft was airborne at 00:19:29 per the BTO). It is consistent with the background rate (1.6 /h).

## Positive controls
* **C1, the 05:03 transient** (E06 3315: SEL 121 dB). Pre-registered prediction: arrival in 05:15:01–05:20:08 if the source lies 900–2,100 km
  along the HA01 210° bearing. **No event with SNR ≥ 6 dB in that recording.** There are two tonal 5–20 Hz events at 05:17:55 (SNR 4.6) and
  05:19:55 (SNR 4.1), below threshold. Per the pre-registration this is *inconclusive*: the source distance may be outside 900–2,100 km, or the arrival may
  be below the Portland threshold. A 121 dB event at Perth Canyon losing ≥ 10–20 dB more to range and the shelf is expected to fall below SEL50 ≈ 110–113.
  **No independent long-range positive control is therefore available for Portland.** Its sensitivity rests on the injection test alone.
* C2: whale calls are detected and routed to `tonal`/`harmonic` as at the E06 sites.

## Interpretation
Portland adds a third open receiver and a geometrically clean path from the southern arc, and the pre-registered search is null.
The null is not informative about location. Detection would have needed an acoustic source ≥ 20–40 dB louder than the "high" E06 scenarios.
This **closes the last open IMOS hydroacoustic dataset** for March 2014. The remaining hydroacoustic routes are all access-blocked:
IMS HA01/HA08 (EarthScope HTTP 204, needs vDEC), OHASISBIO (SEANOE blocked) and AAD/IWC-SORP Kerguelen/Casey 2014 recorders (data.aad.gov.au blocked).

## Limitations
* The clock is uncorrected (no published GPS checks). It is carried as ±30 s, which is irrelevant at these window widths.
* Shelf coupling loss and path loss are estimates, not propagation-code results.
* The detector and classifier were frozen on the Perth Canyon/Kimberley data; Portland's whale-dominated background was not used to re-tune them.
* There is only one logger, so no azimuth is available.

## Files
`download.py`, `p_common.py`, `p_features.py`, `p_detect.py`, `p_blind.py`, `p_inject.py`, `p_physics.py`, `geometry.py`, `control_0503.py`;
`recordings.csv`, `detections_open.csv`, `SEALED_detections_blind_0800-0300.csv`, `blind_*.json/log`, `injection_results.csv`, `thresholds.csv`,
`physics_table.csv`, `geometry.json`, `control_0503_prediction.json`, `background.log`. Raw data and features are in `data/cache/imos/{raw,features}/3274/` (not committed;
re-fetch with `download.py`).
