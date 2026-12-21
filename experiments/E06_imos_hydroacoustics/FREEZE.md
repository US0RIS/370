# E06 pre-registration (frozen before unblinding the 8 Mar 00:00-03:00 UTC detections)

Frozen: 2026-12-21 06:29 UTC (wall clock of the analysis machine). Up to this point the detections between 2014-03-08 00:00 and
03:00 UTC (file SEALED_detections_blind_0800-0300.csv, 232 rows) have been written by detect.py but never read, printed,
or plotted. All detector thresholds and classes were tuned on control nights (4-5, 5-6, 6-7, 8-9, 9-10, 10-11 March,
18:00-06:00 UTC), on the target night outside 00:00-03:00, and on synthetic injections into control files.
Known prior: Curtin reported a low-frequency arrival at RCS (= logger 3315) 01:33:44 and Scott Reef (3250) 01:32:49 UTC;
these lie inside the sealed interval and were NOT inspected before freezing.

## Detection definition (detect.py + classify2.py, as hashed below)
Calibrated pressure, 0.1-s band powers; composite 5-200 Hz SNR = 1-s STA / 60-s running median. Event = run of SNR >= 3 dB
with peak >= 4 dB. Qualifying ("candidate") event: class 'broadband' (>= 2 of 5-20/20-60/60-200 Hz sub-bands >= 3 dB,
excess bandwidth >= 20 Hz, 8-Hz tonality <= 0.6, duration <= 60 s), not 'harmonic' (peaky > 0.55), not 'local'
(700-2500 Hz SNR >= 3 dB and >= half the composite SNR), not 'airgun' (periodic train). Primary SNR threshold 6 dB;
secondary 9 dB.

## Hypothesis windows
7th arc = BTO 18,400 us at 00:19:37 at sea level (arc.py, project BTO model), 20-41 S every 0.25 deg (85 points).
Range r = great circle to the logger; group speed 1.475-1.490 km/s.
* Impact: origin t0 in [00:19:37, 00:40:00]; window [t0min + r/1.490 - 20 s, t0max + r/1.475 + 30 s].
* Implosion train: emissions 5-60 min after t0; window [00:24:37 + r/1.490, 01:40:00 + r/1.475].

## Statistics (blind.py)
* S_I  = max over arc points of sum over loggers of the max SNR (dB) of qualifying events in the impact window (0 if none).
* S_I2 = max over arc points and a single origin time (10-s grid, 00:19:37-00:40:00) of sum over loggers of the max SNR
         in [t0 + r/1.490 - 20 s, t0 + r/1.475 + 30 s] (coherent single-source version).
* S_M  = max over arc points of sum over loggers of the one-sided Poisson deviance N ln(N/mu) - (N - mu) (N > mu), N =
         qualifying events in the implosion window, mu = control-night rate x recorded seconds in the window.
Logger sets: A = 3376+3250 (PRIMARY; identical instruments across all null shifts), B = 3315+3376+3250,
C = 3376, D = 3315+3376 (3315 exists only 8 Mar 00:00 - 9 Mar 00:50, so B/D nulls have ~82 shifts).
Primary test: set A, SNR >= 6 dB, statistics S_I and S_M (two tests; report both; Bonferroni x2 for the headline).
Everything else is secondary.

## Null / look-elsewhere
Same statistic with the whole origin-time grid shifted by k x 900 s (preserves the duty-cycle phase), all k with
windows clear of 8 Mar 00:00-03:00 and >= 80 % of the reference recorded coverage. The max over arc points is inside
the statistic, so the empirical p = (1 + #null >= obs)/(1 + N_null) is look-elsewhere corrected over latitude (and,
for S_I2, origin time). Null quantiles already computed (blind_null.log / blind_null.json).

## Decision rule
"Candidate" only if primary p < 0.05/2 AND the driving event(s) survive adversarial review (timing at both
Perth Canyon loggers, spectral class, presence of similar events on control nights, geometry). Otherwise "negative".

## Hashes
```
46f10d593751b5537d52ee595df01c40fad3df3ac48e2dd68e35e3a59ccd6750  imos_reader.py
d9cbe5dbe7e41bace54a2bbe8c31b633ee48d0ced47acd2fffd00e4263eed134  features.py
39fdcbe62c9314b71efdc6794063196a64517d6b95b240fe5656398ec4ff1932  detect.py
c0f93758c0d19b6180cde437d2e500ca369009c149199d465abc8194e382fd6a  classify2.py
45304ea59b12dcbe9dccc1030e4d35ec5522fa82dd0c6bcf28dca697f78c5bf0  blind.py
2e3c462772cb2a6dc7021b153d7bc0c48cfa750ca5a8090efc79654702b947ab  common.py
b1c6787ec3ce5838b255e5a7a9186b9eb1ed818e106cc95f3555d8436dae4e95  arc.py
2d02eb01762be7d167ea47f437bf646defdab4c5372d7244e906dff16b04e733  SEALED_detections_blind_0800-0300.csv
f159d384cdd31449acf780e4f1cdfcc85dbfefebc48b97d6e9247cd82ef4a9bb  detections_open.csv
a92efc73f80cc4f638db42ee0f78d6038aba86c8f9faf45e39567494daecc893  recordings.csv
```
