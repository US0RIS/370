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
