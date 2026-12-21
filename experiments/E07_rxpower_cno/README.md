# E07 — Can GES receive power and C/N0 constrain heading or attitude? (catalog H047/H192) — feasibility check

**Data.** Full SU log with `rx_power_dbm` and `c_no` (7,196 rows; secondary transcription mirrored from
gmkf7vfyfb-web/MH370-Revisited `data/sita_su_log.parquet`; registry D-satcom). Not yet checked against
the officially released log.

**Observations (accident flight, R1200 unless noted; mean per minute).**

| time | Rx dBm | C/N0 dBHz | context |
|---|---|---|---|
| 16:42–16:43 | −57.9 | 38.8–39.1 | climb, track ≈ 325–330°, ADS-B |
| 16:55–16:56 | −56.5 | 40.7–40.9 | climb, track ≈ 025° |
| 17:06–17:07 | −55.8 to −56.0 | 41.3–41.5 | cruise FL350, track 025° |
| 18:27–18:28 | −54.5 | 42.6–42.8 | after the SDU reboot |
| 19:41, 20:41, 21:41, 22:41, 00:11 | −54.5, −55.5, −54.1, −53.0, −53.3 | 43.0, 40.9, 42.8, 44.6, 43.9 | handshakes |
| 00:19:37 | −53.7 | 43.4 | last burst |
| 18:39 → 18:40 (C-ch) | −41.5 → −49.7 | 55.8 → 48.1 | unanswered call |
| 23:14 → 23:15 (C-ch) | −43.4 → −52.4 | 54.1 → 45.7 | unanswered call |

**Findings.**
1. The ~8–9 dB drop inside each unanswered call happens **in both calls, between the same message
   types** ("Call Progress – Test" → "Channel Release"). It is therefore a protocol or power-level
   effect, not an aircraft manoeuvre. It must not be read as evidence of a turn at 18:40 (adversarial
   check passed: two independent occurrences, identical pattern).
2. R1200 handshake powers vary by only ~2.5 dB over 19:41–00:19. One burst per handshake, with
   burst-to-burst sd ≈ 0.3–0.8 dB (from multi-burst minutes), gives SNR for heading inference of ≲ 3.
3. Inverting heading needs the B777 HGA gain pattern versus azimuth and elevation, the AES transmit
   EIRP/power-control law, and transponder gain stability. None is public. An empirical calibration
   from 9M-MRO's earlier flights would need their tracks, and those ADS-B data are not public for 2014.

**Status: inconclusive (data-limited).** The test cannot be run without the antenna pattern. Value of
information stays moderate if Inmarsat/Boeing data became available. Moved to "needs external data" in
the backlog.
