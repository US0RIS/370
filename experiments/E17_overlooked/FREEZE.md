# E17 pre-registration (frozen before any target-window data were read)

Frozen: 2026-12-21 08:13 UTC (wall clock of the analysis machine).

## What had and had not been looked at when this file was written
* **M1 Portland (IMOS PAPOR 3274).** Raw files for 18:00-06:00 UTC on the nights 4-5 ... 10-11 Mar 2014 were downloaded, and
  features were computed with the unchanged E06 code. `p_detect.py` wrote `SEALED_detections_blind_0800-0300.csv`
  (32 rows, 8 Mar 00:00-03:00 UTC). It has **not** been read, printed or plotted. `detections_open.csv` (646 rows) has not been inspected either,
  except for its row count. The only Portland data looked at so far are `recordings.csv`, i.e. file start and end times,
  and the 05:00-05:50 rows among them, which were used to place the control windows below. No spectrogram or detection list from
  any Portland file has been viewed.
* **M2 GDAS report stream.** This was descriptive and was run before this freeze. It has no blind component, so it is reported as
  exploratory/descriptive, not as a test.

## M1: Portland 3274 blind impact / implosion search (single logger)
Detector and classifier: the **frozen E06 chain**, unchanged. Hashes below: `imos_reader.py`, `features.py`, `detect.py`, `classify2.py`
are identical to the hashes in E06/FREEZE.md. Portland calibration: system gain from the deployment's own white-noise file
`54E49F6D.DAT` (bucket `PAPOR/3274/extras/calibration_raw/`), with the method of E06 and hydrophone sensitivity -196 dB re 1 V/uPa (IMOS
metadata). Clock: UTC = instrument clock, because no GPS clock checks are published for 3274. Every window is widened by +-30 s (CLOCK_UNC_S).

Arc points: the 7th arc (E06 `arc.py`), restricted to **31-41 S** (41 points). Only there does the great-circle path to Portland run
clear of Australia (`geometry.py`). For arc points <= 29-30 S the path crosses SW Australia, and those points are untestable at Portland.
Group speed 1.475-1.490 km/s.
* Impact window: [00:19:37 + r/1.490 - 20 s - 30 s, 00:40:00 + r/1.475 + 30 s + 30 s].
* Implosion window: [00:24:37 + r/1.490 - 30 s, 01:40:00 + r/1.475 + 30 s].
* S_I = max over arc points of the max SNR of qualifying (`candidate`) events in the impact window.
* S_M = max over arc points of the one-sided Poisson deviance of the candidate count in the implosion window, with mu = the control-night
  rate times the recorded seconds.
* Primary: SNR >= 6 dB, both S_I and S_M (Bonferroni x2). Secondary: SNR >= 9 dB.
* Null: the origin grid is shifted by k x 900 s. Valid shifts keep >= 80 % of the reference recorded coverage and stay clear of the
  sealed interval. p = (1 + #null >= obs)/(1 + N).
* Decision: "candidate" only if p < 0.025 AND the driving event survives adversarial review: spectral class, similar events on control
  nights, consistency with any concurrent Perth Canyon/Kimberley record (E06 sealed set, already unblinded), and geometry.
  Otherwise "negative". A null is to be reported together with the measured injection SEL50/SEL90 and the physics expectation
  (`p_physics.py`: central impact 68-72 dB, high scenario 90-94 dB re 1 uPa^2 s at Portland). It is not to be reported as an exclusion
  of any location.

## M1 positive controls (pre-registered predictions, outside the sealed interval)
* **C1, the 05:03 transient** (E06: 3315 05:03:02.4, SEL 121 dB; Curtin: HA01 bearing 210 deg). For a source on that bearing at distance D
  from HA01, Portland arrival = t_PC + (d_POR - d_PC)/c +- 30 s (`control_0503_prediction.json`). The Portland recording
  05:15:01-05:20:08 covers D ~ 900-2100 km; 05:00:01-05:05:08 and 05:30:01-05:35:08 cover no D in 100-3500 km.
  Test: is there an event (any class) with SNR >= 6 dB in 05:15:01-05:20:08 whose spectrum is broadband 5-60 Hz? If yes,
  D is read from its time, and Portland's long-range sensitivity is confirmed. If no, the control is inconclusive: D may lie outside the
  covered range, or the arrival may be too weak.
* **C2, airgun trains / whale calls / control-night candidate rate**: reported as background, as in E06.
* **C3, injection** (`p_inject.py`): SEL50/SEL90 for the two E06 waveforms in 50 random control files.
* The 01:33 event (E06) **cannot be tested at Portland**. The paths from a Carlsberg-Ridge or any NW source, and from the HA01-bearing arc
  point 26.7 S, cross SW Australia (7-15 % of the great circle over land). Whatever Portland shows at 01:3x-02:xx is therefore not to
  be interpreted as that event.

## Hashes
```
3629388453e582216709437369f9c9d1a1daf6989bea9a5f6d5eacc26a60e413  M1_portland_hydroacoustic/p_common.py
7d2f7dc0f9b22dc32770d1e1ad2a79a6030c206dcc0788724bb1ca5ddb10d994  M1_portland_hydroacoustic/p_features.py
0a319b8b71d5f5c93815614ed42d49093d70063fb4df401ee81c8b5ceb92dc03  M1_portland_hydroacoustic/p_detect.py
36606bf9b44dcfef983f3a639d09d1ca6576efa121e49bd4e85486e514c490fe  M1_portland_hydroacoustic/p_blind.py
46338b25e61102d8b1185bd8f1a6e4a8d55f9ed18481bfe76f07a17580d6270e  M1_portland_hydroacoustic/p_inject.py
f253a383ed807297ccdf049b7d230524b45b89b9ab4b9026f8aba34f7947c925  M1_portland_hydroacoustic/p_physics.py
366b77fb6196703d55ae6f7f26cf7a747cafd30c6bae2fbc34786bcc76e22fd2  M1_portland_hydroacoustic/geometry.py
dcdff080d90a0a955aefa1be874165070e233c9599745a158dcc9688ffe33b54  M1_portland_hydroacoustic/control_0503.py
ae103cbbd6f42346fb4ebf663cd0c0cc2db29fca8fd91abd821378e437358a11  M1_portland_hydroacoustic/SEALED_detections_blind_0800-0300.csv
e7ba8b08196673333112d2b167c4104a292a3ccb25135b918d2aa8b80977dcd7  M1_portland_hydroacoustic/detections_open.csv
a935ade032ea59b883207c9e5bfc455e1dd6346e1f8fe088706c62a55c8b7d4b  M1_portland_hydroacoustic/recordings.csv
46f10d593751b5537d52ee595df01c40fad3df3ac48e2dd68e35e3a59ccd6750  ../E06_imos_hydroacoustics/imos_reader.py
d9cbe5dbe7e41bace54a2bbe8c31b633ee48d0ced47acd2fffd00e4263eed134  ../E06_imos_hydroacoustics/features.py
39fdcbe62c9314b71efdc6794063196a64517d6b95b240fe5656398ec4ff1932  ../E06_imos_hydroacoustics/detect.py
c0f93758c0d19b6180cde437d2e500ca369009c149199d465abc8194e382fd6a  ../E06_imos_hydroacoustics/classify2.py
b1c6787ec3ce5838b255e5a7a9186b9eb1ed818e106cc95f3555d8436dae4e95  ../E06_imos_hydroacoustics/arc.py
2e3c462772cb2a6dc7021b153d7bc0c48cfa750ca5a8090efc79654702b947ab  ../E06_imos_hydroacoustics/common.py
```
