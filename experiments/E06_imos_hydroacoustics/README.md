# E06: IMOS passive-acoustic loggers (Perth Canyon 3376 + 3315, Kimberley/Scott Reef 3250): blind search for impact and implosion signals

**Status: NEGATIVE (pre-registered blind search). The pipeline reproduces the prior ~01:33 UTC arrival, and that arrival is
geometrically inconsistent with the 7th arc.** Hypotheses H081, H082, H095, H097, H105.

## Question
Do the open IMOS sea-noise loggers contain an impulsive broadband arrival (impact, cavity-collapse doublet) or a train of
implosion arrivals from a 7th-arc source (20–41°S) that is more common in the predicted arrival windows than on control
nights? What received levels would such sources produce, and what can the loggers detect?

## Data provenance (all public, s3://imos-data, anonymous HTTPS)
| item | source | notes |
|---|---|---|
| `IMOS/ANMN/Acoustic/MH370.zip` (566 MB) | Curtin CMST curated set, 2016 | 100 raw .DAT per logger for **3315** (2nd Perth Canyon logger, "RCS" in Curtin reports; not in the per-day folders), **3376**, **3250**, 8 Mar 00:00 – 9 Mar ~00:55 UTC; calibration files; metadata (clock drift, sensitivities); drift-corrected file start lists; Curtin reports 2014-30 and Scott Reef 2014 |
| `PAPCA/3376/2014030x/raw/*.DAT`, `PAKIM/3250/...` | IMOS per-day folders | 18:00–06:00 UTC nights 4–5, 5–6, 6–7, 7–8 (first half), 9–10, 10–11 Mar plus 9 Mar 01–06 (568 files, 2.2 GB). A zip file and the same bucket file were checked byte-identical |
| reader | `code/NL_load_logger_data_new.m` (+ `load_loggerdatanew.m` in the zip) | ported to `imos_reader.py` |

Total download ≈ 2.9 GB. The zip was deleted after extraction. The cache (`data/cache/imos/`, gitignored) holds the extracted
.DAT files (needed for re-runs) and 161 MB of per-file features. Small metadata files were copied to `data/raw/imos/` (SHA256SUMS appended).

**Recording schedule** (`recordings.csv`: 869 files with exact drift-corrected start/end): every logger records 307.0 s every 900 s at 6 kHz.
The files are 307 s long, not 300 s (the MATLAB reader truncates to 300 s; ours reads every sample). On 8 Mar the windows are:
3315 starts at :59:35/:14:35/:29:35/:44:35 (+5:07), 3376 at :05:03/:20:03/:35:02/:50:03, 3250 at :59:46/:14:45/... 3315 and 3376 are
set to record one after the other, so **Perth Canyon covers ~2/3 of each 15 min** (gap ≈ :10:10–:14:35). This is more coverage
than catalog H081 assumed (3376 only). 3376 opened 19 s late at 01:35:21. Kimberley covers 1/3, in phase with 3315. **The two Perth Canyon loggers never record at the same time**,
so their 2.8-km baseline cannot give a back-azimuth.

**Timing.** UTC = instrument clock (footer 'First Data' + ticks/65536) − linear drift between the two GPS clock checks
(3376: −0.021 → −5.435 s; 3315: −0.021 → +31.761 s; 3250: +0.001 → +30.686 s). This reproduces Curtin's drift-corrected
start lists to < 1 ms for all 300 zip files. Curtin quotes the absolute accuracy as ±0.25 s.

**Calibration.** System gain = Welch PSD of the pre-deployment white-noise file minus (−90 dB re V²/Hz). About 40 dB flat from 30 Hz to 2.8 kHz,
with a deliberate roll-off of 18–21 dB at 2 Hz and 29–30 dB at 5 Hz. Hydrophone sensitivity: 3376 −196.0, 3315 −197.8, 3250 −197.7 dB re 1 V/µPa
(the metadata say "re V²/Pa²", but the values only make sense as re 1 V/µPa). Header gains are PG=010, G=001, band LF=8 Hz, HF=2800 Hz.
Pressure is obtained by FFT-domain division and is set to zero below 5 Hz. Typical background in 5–200 Hz: PC ≈ 101 dB re 1 µPa, KIM ≈ 104 dB re 1 µPa.

## Method
1. `features.py`: calibrated 0.1-s band powers (5–20, 20–60, 60–200, 200–700, 700–2500 Hz), a 0.5-s LF spectrogram, 1-s kurtosis and a whole-file PSD.
2. `detect.py`: energy detector. Composite 5–200 Hz SNR = 1-s STA / 60-s running median. An event is a run ≥ 3 dB with peak ≥ 4 dB.
   Features per event: sub-band SNRs, duration, rise time, excess bandwidth, tonality, "peakiness" (share of excess energy in the 8 strongest
   1.95-Hz bins), SEL and RMS level.
3. `classify2.py` assigns classes, defined on control data only:
   - `airgun`: periodic trains with an inter-event interval of 6–30 s within ±1.5 s.
   - `local`: 700–2500 Hz content comparable to the LF excess.
   - `harmonic`: peaky > 0.55, i.e. whale call stacks.
   - `tonal`, `lf_only`, `other`.
   - `candidate`: broadband 5–200 Hz events that are none of the above. Candidates are the qualifying events for the search.
4. Physics (`physics.py`):
   - Received SEL = ESL − TL − coupling − blockage − receiver-site loss.
   - TL: spherical to 1 km, then cylindrical, plus Thorp absorption at 50 Hz.
   - Blockage is estimated from approximate outlines of Broken Ridge, Naturaliste, Exmouth and Wallaby/Zenith. No digital bathymetry was reachable (ERDDAP is blocked), so these are hand estimates.
   - Receiver-site loss: Perth Canyon upslope 5–15 dB; NW-shelf 216 m 10–30 dB.
   - Impact: KE = ½·1.74e5 kg·v², with v = 120/200/250 m/s and acoustic efficiency 1e-5/1e-4/1e-3, 30 % of energy in band, surface coupling loss 30/20/10 dB.
   - Implosion: E = P·V, V = 0.02/0.3/3 m³ at 1000 m depth, efficiency 0.01/0.05/0.2.
   - Bubble period from the Rayleigh–Willis energy form **T = 1.14 ρ^½ P^(−5/6) E^(1/3)** (SI units, P absolute hydrostatic). It agrees within 5 % with the Willis TNT form 2.11 W^(1/3)/(d+10)^(5/6).
   - Result: T ≈ 1.6–30 ms for 0.02–3 m³ at 300–4000 m. These are resolvable in principle at 6 kHz, but long-range dispersion and absorption above ~300 Hz make a cepstral depth gauge (H105) impractical at 1500–4800 km.
5. `inject.py`: sensitivity measured by injection. Synthetic 8–100 Hz transients are added to calibrated pressure of 100 random control files, then the full
   feature → detector → classifier chain is re-run. 2 waveforms × 12 levels × 50 files × 2 sites.
6. `blind.py`: pre-registered statistics, frozen in `FREEZE.md` (code and sealed-file SHA-256) **before** the 8 Mar 00:00–03:00 detections were read.
   - S_I: impact window, max over arc of the summed max SNR across loggers.
   - S_I2: single-origin coherent version of S_I.
   - S_M: implosion-train Poisson excess.
   - Look-elsewhere-corrected empirical null: the whole origin grid is shifted by k×900 s, preserving duty-cycle phase. There are 327 valid shifts for the primary set and 82 when 3315 is included.

## Controls
**Background, false-alarm rate per recorded hour, control nights, SNR ≥ 6 dB, `candidate` class:**

| logger | rate/h (≥6 dB) | rate/h (≥9 dB) | dominant other sources |
|---|---|---|---|
| 3376 Perth Canyon | 1.3 | 0.33 | airgun trains on 6 of 7 nights; pygmy-blue-whale harmonic calls (~12 /h, 15–30 Hz) |
| 3315 Perth Canyon | 3.8 (one night only) | 0.84 | same airgun survey; whale calls |
| 3250 Kimberley | 28.7 | 19.8 | local impulsive clicks; Bryde's-type 25–60 Hz calls (~80 /h); occasional airguns |

**Positive controls** (`fig_positive_controls.png`, `summary.py`):

| source | result |
|---|---|
| Seismic airgun survey | Seen at Perth Canyon on 6 of 7 nights: 730 shots at 3376, 250 at 3315. Shot interval 11.4–11.9 s, 5–120 Hz. Median received level 110 dB re 1 µPa (1 s), SEL 111 dB re 1 µPa²s, median SNR 7 dB. Also seen at Kimberley, louder: SEL 125 dB re 1 µPa²s |
| Long-range transient received at HA01 05:03 UTC (bearing 210°; Curtin table 3) | Detected at 3315, 05:03:02.4 (Curtin 05:03:01): SNR 15.3 dB, RL 117 dB re 1 µPa, SEL 121 dB re 1 µPa²s, class `candidate` ✔ |
| Weak HA01 transient 05:14:28 (Curtin RCS 05:18:13) | Detected at 05:18:16, SNR 6.6 dB, but labelled `harmonic` (peaky 0.57, whale tones overlapping). **A miss of the frozen classifier** |
| Whale calls | Pygmy-blue-type 15–30 Hz harmonic calls ≈ 11–12 /h at Perth Canyon; 25–60 Hz calls ≈ 80 /h at Kimberley. Correctly routed to tonal/harmonic |
| Earthquake T-phases from a catalog | Not done: no earthquake catalog is reachable from here (USGS/ISC blocked, see E04). The HA01-confirmed 05:03 arrival is the nearest substitute |

**Thresholds from injection** (`fig_injection.png`, `thresholds_all.csv`). Detection as `candidate` with SNR ≥ 6 dB, SEL in 5–200 Hz (dB re 1 µPa²s):

| site | waveform | SEL50 | SEL90 |
|---|---|---|---|
| Perth Canyon (3376) | dispersed (1-s rise, 3-s decay) | 110 | 124 |
| Perth Canyon (3376) | impulsive (0.3 s) | 108 | 120 |
| Kimberley (3250) | dispersed | 116 | ≈133 (plateau ~70–90 %) |
| Kimberley (3250) | impulsive | 112 | not reached (≤ 72 %) |

## Physics: expected received levels (`physics_table.csv`, `fig_physics.png`)
Ranges from the arc: Perth Canyon 1495–3146 km; Kimberley 1919–4755 km.
Impact first arrival at Perth Canyon: 00:36–00:55 UTC (t0 = 00:19:37) or up to 01:15 (t0 = 00:40).

| arc lat | PC range | PC path obstacles (est.) | impact SEL central [low–high] | implosion SEL central [low–high] | KIM impact / implosion central |
|---|---|---|---|---|---|
| 37°S | 2368 km | Naturaliste Plateau | 88 [63–109] | 99 [80–115] | 44 / 55 (Broken Ridge + Exmouth blocked) |
| 33°S | 1864 km | none | 95 [71–117] | 107 [88–123] | 47 / 58 |
| 31°S | 1689 km | Broken Ridge (source on ridge) | 79 [54–101] | 90 [71–106] | 48 / 59 |
| 27°S | 1503 km | none | 97 [73–119] | 109 [90–125] | 68 / 79 |
| 21°S | 1626 km | Wallaby/Zenith | 92 [67–114] | 103 [84–119] | 66 / 77 |

Interpretation:
- At Perth Canyon the central-case impact is 13–30 dB below SEL50. Only the high-coupling impact scenario (efficiency ~1e-3, 10 dB coupling) north of 32°S, or at 33–35°S, reaches SEL90.
- Central-case implosions (0.3 m³ at 1000 m) are near SEL50 only at 25–29°S and 33–35°S.
- Kimberley is 30–60 dB short for every scenario south of 29°S and is not a useful receiver for this question.
- Implosion arrival coverage is close to the duty fraction: 0.68 at Perth Canyon on 8 Mar, 0.34 at Kimberley.
- Impact coverage (t0 between 00:19:37 and 00:40, `coverage.py` → `coverage.txt`): Perth Canyon 54–75 % depending on latitude; both sites together 7–38 %.

## Blind-search result (unblinded after FREEZE.md; `blind_unblind.log`, `blind_unblind.json`)
| logger set | SNR | S_I obs (p) | S_I2 obs (p) | S_M obs (p) |
|---|---|---|---|---|
| **A: 3376+3250 (primary)** | 6 dB | 27.9 (0.18) | 27.9 (0.15) | 0 (1.0) |
| A | 9 dB | 27.9 (0.15) | 27.9 (0.14) | 0 (1.0) |
| B: 3315+3376+3250 | 6 / 9 dB | 27.9 (0.34 / 0.17) | 27.9 (0.18 / 0.12) | 0 (1.0) |
| C: 3376 | 6 / 9 dB | 0 (1.0) | 0 (1.0) | 0 (1.0) |
| D: 3315+3376 | 6 / 9 dB | 0 (1.0) | 0 (1.0) | 0 (1.0) |

- **No Perth Canyon logger has a single qualifying (`candidate`, SNR ≥ 6 dB) detection anywhere in the impact or implosion windows.**
  8 Mar 00:00–03:00 holds 2 candidates at 3376 (02:50:45, SNR 5.3) and none at 3315.
- The implosion-window counts are at or below the control expectation for every arc point.
- The only contributor to S_I is a Kimberley event at 01:16:35 (SNR 28). It is a 0.3-s spike-like local impulse (`fig_0133_event.png`, left panel), not a dispersed SOFAR arrival. It maps to 41°S, where the Kimberley path is blocked and predicted levels are ~70 dB below threshold. Similar events occur at Kimberley at 29–57 per recorded hour.
- A post-hoc check that relaxes the harmonic veto to peaky > 0.75 (not pre-registered; `blind_posthoc.log`) is also null (all p ≥ 0.23 except set D S_M p = 0.39).

What this rules out, model-dependently. With Perth Canyon recording 2/3 of the time on 8 Mar and P(detect) ≈ 0.9 at SEL ≥ 124 dB, a train of ≥ 3 implosions each delivering SEL ≥ 124 dB re 1 µPa²s at Perth Canyon would have given at least one candidate with probability ≈ 0.93. None was seen.
With the central TL and coupling this corresponds to trapped-gas volumes of order ≥ 10 m³ (25–29°S) to ≥ 100 m³ (37°S) at 1000 m, at 5 % efficiency. For an impact it requires an acoustic efficiency of ≳ 1e-2 north of 29°S.
These bounds inherit the order-of-magnitude source-model uncertainty (±20 dB).

## Re-examination of the ~01:33 UTC event (`event0133.py`, `fig_0133_tdoa.png`, `fig_0133_event.png`)
- **Reproduced.** Our independent drift correction and detector find it at 3315 (Perth Canyon "RCS") with peak 01:33:43.3 (SNR 9.5 dB, SEL 120 dB re 1 µPa²s), and at 3250 (Scott Reef) with 01:32:52.5 (SNR 23 dB).
  In the 3–20 Hz envelope the onsets are 3315 at 01:33:39.7 and 3250 at 01:32:48.0; the peaks are 01:33:46.8 and 01:32:49.3. Curtin's picks are 01:33:44 and 01:32:49.
  The frozen classifier labels both `harmonic` (peaky 0.57/0.59 because of concurrent whale tones). They therefore did not enter the blind statistics, which is a documented limitation.
- **Timing at both loggers.** The signal arrives at Kimberley **52 s (onsets) to 58 s (peaks) before** Perth Canyon.
  For every 7th-arc point at 20–41°S the predicted difference t(PC) − t(KIM) is −107 to −1093 s: Perth Canyon is always 300–1600 km closer to the arc than Kimberley.
  The mismatch is ≥ 160 s, against clock uncertainties of < 1 s (≤ 15 s even if the drift correction were wrong). **If both arrivals come from one source, that source is not on the 7th arc.**
  The Kimberley level is higher (122 vs 110 dB re 1 µPa), which also favours a source to the north-west.
- **Back-azimuth.** None is available from IMOS: the PC loggers never record simultaneously, and 3376 started at 01:35:21.
  Curtin's HA01 bearing (301.6°, not re-derived here because HA01 data are restricted) crosses the arc at 26.7°S. That point predicts t(HA01) − t(PC) = +48 s versus Curtin's +66 ± 4 s, and t(PC) − t(KIM) = −651 s versus +52 s observed.
- **Timing plausibility.** An arc source at 26.7°S would have emitted at ~01:16:45, 57 min after 00:19:37. That is within an implosion-train window but at its far end, and ~70 min after the probable impact for a later t0.
  The matching Kimberley arrival would fall at ~01:44:20–01:44:36. Kimberley started recording at 01:44:45 and shows no elevated 3–20 Hz energy (88–93 dB vs file median 93 dB), so this is inconclusive.
- Similar events on control nights: 3315 shows 3.8 candidate-class events/h on its control night. The 05:03 UTC HA01-confirmed transient at 3315 is spectrally similar and stronger (SEL 121 dB re 1 µPa²s), so events of this kind are not rare.
- **Conclusion:** consistent with Curtin's own 2014 Scott Reef conclusion (a geological source near the Carlsberg Ridge). Not consistent with MH370 on the 7th arc.

## Strongest objections / limitations
1. **Sensitivity, not absence, dominates.** Central-case impact levels are 10–30 dB below the measured Perth Canyon SEL50, so the null mainly constrains unusually loud sources. The source models (efficiency, coupling) are uncertain by ±20 dB.
2. **Blockage and slope losses are hand estimates.** No bathymetry grid was reachable. A proper PE/normal-mode run over GEBCO could move the PC numbers by ±10 dB, especially around Broken Ridge (31–32°S) and the Naturaliste Plateau.
3. **The frozen harmonic veto misclassified real long-range arrivals** that overlapped whale tones: the 05:18 control and both 01:33 arrivals. The post-hoc relaxed run is also null, but a whale-tone-subtracting detector would be better.
4. **Kimberley is nearly useless.** The background is high (local clicks and calls), detection plateaus below 90 %, and paths from the southern arc are blocked. Its contribution to the primary statistic adds noise.
5. **The null is built from 6–7 nights.** Time-of-night structure (airgun surveys switching on and off) makes the shifted-origin null non-stationary. The 3315 null has only 82 shifts.
6. **The detector targets dispersed 1–60 s arrivals in 5–200 Hz.** A doublet/cepstral (H095/H105) analysis was not run on detections, because none qualified at Perth Canyon. At these ranges the 1–30 ms bubble periods would be smeared and absorbed in any case.
7. **The Curtin data subset was curated** (the zip) and might have been selected around the event of interest. The per-day bucket files for 3376/3250 are byte-identical, which mitigates this.

## Files
- Code: `imos_reader.py`, `download.py`, `features.py`, `index.py`, `detect.py`, `classify2.py`, `inject.py`, `thresholds.py`, `physics.py`, `arc.py`, `blind.py`, `blind_posthoc.py`, `event0133.py`, `summary.py`, `snippet.py`, `common.py`
- Tables: `recordings.csv`, `detections_open.csv`, `SEALED_detections_blind_0800-0300.csv`, `rates_by_class.csv`, `injection_results.csv`, `thresholds*.csv`, `physics_table.csv`, `event0133_arc_predictions.csv`, `blind_*.json`, `blind_*.log`
- Figures: `fig_positive_controls.png`, `fig_injection.png`, `fig_physics.png`, `fig_rates.png`, `fig_blind_spectrograms.png`, `fig_0133_event.png`, `fig_0133_tdoa.png`
- `FREEZE.md`: pre-registration with hashes
