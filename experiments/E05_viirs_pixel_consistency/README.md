# E05 — Is the Ulich & Bodin (2026) Suomi-NPP VIIRS-DNB candidate consistent with the Inmarsat data?

**Claim tested** (as summarised in the public audit README of R. Pinho, 2026; the original Zenodo record
doi:10.5281/zenodo.24509766 is *restricted-access*, checked 2026-12-21, so its stated manoeuvre sequence could not be read): a DNB pixel at
**18:55:37 UTC, 5.3686°N 94.1292°E** (parallax-corrected 5.3572°N 94.2083°E at FL380) may be MH370, and a
constant true track of **185.84°** at M0.828 from there fits BTO/BFO and ends near **37.36°S 89.53°E**.
We did **not** re-examine the imagery (NASA LAADS is blocked here); we test only the geometry and the
SATCOM consistency, using our independently validated model (E01).

## A. After the pixel (`run.py`, `endpoints.py`)
Grid search over track/heading, Mach, FL for each autopilot mode, starting at the pixel at 18:55:37, scored
against all 13 BTO/BFO measurements from 19:41 to 00:19 (same σ as E02).

| start | mode | best param | Mach | FL | χ² (13 meas) | end 00:19:29 |
|---|---|---|---|---|---|---|
| raw | CTT | 185.85° | 0.775 | 260 | 10.2 | 37.33°S 89.45°E |
| raw | LNAV | 185.45° | 0.835 | 410 | 10.5 | 37.38°S 89.46°E |
| parallax | CTT | 186.25° | 0.775 | 250 | 9.3 | 37.53°S 89.18°E |
| parallax | LNAV | 186.35° | 0.785 | 260 | 8.7 | 37.78°S 88.69°E |
| either | CTH / CMT / CMH | — | — | — | 28 / 38–42 / 169 | rejected |

* **Reproduced:** the best constant-true-track solution from the pixel (185.85°) and its end point
  (37.33°S 89.45°E) agree with Ulich & Bodin's 185.84° and 37.36°S 89.53°E.
* **Not discriminating:** E02's free-start LNAV/CTT ensemble reaches χ²_min = 7.6/8.6 with the same
  measurements plus a start-arc term. The pixel constraint costs only Δχ² ≈ 1–3 (1 dof), i.e. the
  post-19:41 SATCOM data neither confirm nor refute the pixel. Speed and FL are degenerate (Mach 0.775
  at FL250–260 ≈ Mach 0.835 at FL410).

## B. Before the pixel (`pre1941.py`, `twoleg.py`) — a new, independent constraint
1. The 18:22 military radar position (≈6.5°N 96.5°E, Ashton et al. 2015) and the 18:28:06 BTO
   (12,500 µs) place the aircraft at **≈6.0–6.8°N, 95.9–96.0°E at 18:28** (ground speed ≤ ~510 kt).
2. From there the pixel is only **200–230 km** away, but there are 27.5 min to cover it. A direct
   path implies a mean ground speed of **≈240–270 kt**, far below normal cruise.
3. On a direct, level path the predicted 18:40 C-channel BFO is **114–120 Hz**, against **88 and 90 Hz**
   observed (σ ≈ 7 Hz). That is a 3.5–4.5σ misfit per measurement. Fitting it on a direct path needs a
   descent of about **1,200–1,400 ft/min** at 18:40 (BFO sensitivity −4.4 Hz per m/s of descent), *plus*
   the very low ground speed.
4. Exhaustive two-leg search (constant GS, level flight): the 18:40 BFOs and the pixel *can* be fitted
   (χ² ≈ 0) by flying **SSW (track 184–212°) for 150–300 km, then turning W–NNW (270–348°)** to reach the
   pixel at 18:55:37, at GS 400–500 kt. The aircraft would then be heading **west to north-north-west at
   the pixel**, and would have to turn **again**, by 120–200°, at or just after the pixel, to take up the
   185.8° track that fits the later arcs.

**Interpretation.** The pixel is geometrically possible, but only if MH370 made at least two large turns
between 18:28 and ~18:56 (south, then back west/north-west, then south again), or flew slowly while
descending at ~1,300 ft/min at 18:40. Neither is excluded by physics, but both are added assumptions that
the pixel hypothesis needs and the simpler "turn south once after 18:28" hypothesis does not. Any Bayesian
weighting of the pixel must include the prior probability of such a manoeuvre sequence. **Status:
reproduced (trajectory part); new tension identified (pre-pixel kinematics); imagery not re-examined.**

**Caveats.** The 18:22 radar position is published only to whole arc-minutes. The δf_sat+δf_AFC term at
18:40 is interpolated between the ATSB 18:25 (10.7 Hz) and 19:41 (−0.5 Hz) values. The satellite entered
eclipse around 19:00–20:20 UTC, so this term may not be linear: an error of up to ~±5 Hz is plausible.
This does not remove the 25–30 Hz direct-path misfit.


---
# Round 2 (2026-12-21): re-test against the authors' stated route, sensitivity analysis, literature check

## What the authors actually propose (sources read 2026-12-21)
- [mh370map.com, "MH370 Satellite Image: The Light off Sumatra at 18:55 UTC"](https://mh370map.com/mh370-satellite-light)
  (12 Dec 2026, which summarises the 13 Dec live stream with J. Wise), and
  [Changing Times, 13 Dec 2026](https://changingtimes.substack.com/p/mystery-point-of-light-found-in-weather).
  Iannello's blog post (mh370.radiantphysics.com) could not be reached from this environment (connection failed).
- Route v3.6: last radar 18:22:12 (stated as confirmed to 1–2 NM using NDA military radar and a cross-check
  against UAE343 ADS-B). A ~15 NM right offset from N571 via a 40–45° turn, then parallel at ~296°. Turn south
  18:36:39–18:40:13 to a constant **true** track of 186°. No further inputs; fuel exhaustion at the 7th arc.
- The authors' own caveats: one point of light; a boat without AIS can't be excluded; the light was absent on
  the next pass; the end point (~37.3–37.4°S) lies **inside** the 2014–17 sonar area.

## Objection 1 (pre-pixel kinematics): **withdrawn for the authors' route**
Round 1 assumed a *direct* path from the 18:28 arc to the pixel. The authors' route does not take that path:
it keeps going NW on the offset, then makes one left turn to the south. `sensitivity.py` parametrises that
family (11 route parameters plus 3 nuisance terms) and scores it against 7 BTOs (18:25–18:28), 3 BFOs (18:28)
and the 2 C-channel BFOs at 18:40.

| fit | SATCOM χ² (12 meas.) | pixel miss | notes |
|---|---|---|---|
| best route family **with** pixel | 3.33 | 0.39 km | M0.798, FL373, turn starts 18:36:08, bank 15°, track 191° |
| best route family **without** pixel | 2.76 | 65.92 km | |
| turn start fixed at 18:36:39 (authors) | 3.55 | ~0 km | |

- Cost of forcing the route through the pixel: Δχ² ≈ 0.6. **The
  pre-pixel SATCOM data are fully compatible with the pixel.** A level southbound track predicts BFO ≈ 88 Hz at
  18:40 (observed 88/90). The round-1 "114–120 Hz" figure applies only to a direct path.
- Radar fix moved ±3 NM along or across N571, then refit: χ² 2.8–3.97. Insensitive.
- Altitude: FL300/380/410 fit equally well (χ² ≈ 3). The FL340 refit (χ² 14) is a search failure of the
  stochastic optimiser, not a physical exclusion.
- Final true track before the pixel (`track_continuity.py`): any value from 182° to 194° fits (χ² 3.2–5.3).
  So the 185.85° track that fits the later arcs can be flown unchanged through the pixel.
  **No extra turn is needed.**
- The 18:25:27–18:27:08 BFOs (excluded as OCXO warm-up after log-on, following ATSB/DSTG practice) would add
  χ² = 16.05 (predicted ~158 Hz against 142/176/172 observed). Every route has the same
  problem; it does not discriminate.

## Is the pixel *predicted* by the SATCOM data? (Monte Carlo, N = 10000)
Prior: d_beyond U(6,14) NM; cross-track N(0,1.5) NM; Mach U(0.78,0.86); FL U(300,410); offset start
U(18:22:12, 18:26); offset angle U(30,50)°; offset distance U(10,20) NM; parallel-track error N(0,2)°; turn
start U(18:30, 18:42); bank U(10,30)°; final track U(178,196)°; VS at 18:40 N(0,1) m/s; AFC/eclipse error at
18:40 N(0,3) Hz; BFO bias drift N(0,2) Hz.
- 45% of prior samples satisfy the SATCOM data (χ² < 21.0, the 95th percentile for 12 dof).
- Among those, the miss distance from the pixel at 18:55:37 has median **65.65 km** (5–95%:
  15.26–169.61 km). Only 0.09% pass within 2 km and
  0.6% within 5 km.
- The miss distance is driven almost entirely by the **turn-south time** (Spearman ρ = -0.862)
  and secondarily by the final track (ρ = -0.201).
  Radar position, altitude, wind and BFO nuisance terms hardly matter.
- **Interpretation:** the pixel is *allowed*, not *predicted*. The SATCOM data spread the 18:55 position over a
  band ~100+ km long, along which the turn time slides the aircraft. The authors' statement that their route was
  derived before the light was found gives some protection against tuning, but the pixel's evidential weight
  then depends almost entirely on the imagery's false-positive rate within that band. That is E12, which is
  blocked on the Earthdata token.

## Objection 2 (end point inside the 2014–17 search area): **stands, but is weaker than stated in round 1**
- The authors address it: about 2% of the area was poorly covered because of terrain, and the search was tuned
  for ~2 m³ pieces.
- ATSB, *The Operational Search for MH370* (2017), pp. 87–97: about 98% sonar coverage in a single pass. The
  remaining ~2% were data holidays (terrain avoidance, shadow, off-track, equipment) rated **0%** confidence of
  detection; many were later infilled by AUV. Lower-probability-of-detection areas (~2%) were rated 50–90%
  (nominal 70%), and good coverage >95%. In a shipwreck validation test, low-lying debris (<25 cm high, pieces
  near 1 m) in a 300 × 250 m field was detected. Gaps smaller than 200 × 200 m were judged unable to hide a
  whole debris field.
- **Correction to round 1:** the E08 mask is built from *bathymetry* (MBES/L3) grids. It does not show the ATSB's
  side-scan data-holiday or low-detection polygons, so the round-1 claim "no holes > 0.2 km within 30 NM" says
  nothing about side-scan detection holes. The ATSB holiday polygons were not found in any public release
  checked so far (status: inaccessible).
- Combined, using ATSB's own ratings: P(miss | wreck inside the 2014–17 area near 37.4°S) ≈ 0.05–0.10. That
  figure is the ATSB's rating, not independently validated. Ulich's compact-field scenario (≈200 m × 500 m)
  is at the scale of the ATSB's validation test. So the residual chance comes mostly from 0%-confidence
  holidays that were never infilled, not from the debris being too small.

## Status
- Trajectory consistency: **reproduced and robust** (pre- and post-pixel).
- Pre-pixel objection: **withdrawn** (it applied only to a direct path).
- Search-coverage objection: **stands**. Quantitatively it rests on the ATSB detection ratings (P(miss) ≈ 5–10%).
- The pixel itself: **unverified candidate**. Its value hinges on the imagery false-positive census (E12, blocked).
