# Top 20 mechanisms by expected information value per unit cost

Ranking basis: `eiv_per_cost` in `calc/ranking.csv` (see README). Supporting datasets and the core evidence that has
already been exhausted (BTO/BFO, search coverage, beached debris) are left out of the list. They score high only
because they are certain, and they remain the baseline that every test below is conditioned on. Three closely
coupled entries are folded into their parent and noted in place. Scores are subjective priors. The reasoning is given
so the ordering can be challenged.

**R** = data verified reachable from this workspace (or the test runs on local data). **L** = local data already in `data/raw/`.

| # | ID | mechanism | f | p | i | cost | score | data |
|---|---|---|---|---|---|---|---|---|
| 1 | H097 | Sinking implosions in IMOS Perth Canyon + Kimberley loggers | .85 | .20 | .65 | low | .111 | R |
| 2 | H045 | SDU OCXO drift as an equipment-bay thermometer (BFO residual trend) | .90 | .30 | .35 | low | .095 | L |
| 3 | H105 | Implosion depth-vs-time sequence as a sinking gauge (discriminant for H097/H096) | .70 | .15 | .60 | low | .063 | R |
| 4 | H046 | BFO burst-to-burst scatter as manoeuvre/turbulence indicator | .90 | .30 | .20 | low | .054 | L |
| 5 | H095 | Water-entry cavity-collapse doublet (impact signature, entry speed) | .70 | .15 | .40 | low | .042 | R |
| 6 | H047 (+H192) | Rx Power / C/No fields of the unredacted GES log → HGA gain → heading/attitude | .25 | .60 | .70 | med | .035 | request |
| 7 | H005 | Linear contrail in night polar-orbiter split-window IR | .50 | .20 | .95 | med | .032 | ERA5 pre-screen R; imagery not |
| 8 | H082 | Impact pulse in IMOS Kimberley logger (second receiver; not in Curtin's public work as far as I know) | .80 | .05 | .70 | low | .028 | R |
| 9 | H084 | Impact T-phase on island seismometers (COCO, DGAR, NWAO, XMIS) | .30 | .10 | .80 | low | .024 | IRIS blocked |
| 10 | H208 | Absence of debris on Sumatra/Java (northern-origin test) | .30 | .30 | .20 | low | .018 | model work |
| 11 | H209 | Young-contrail ice via night 3.7-11 µm BTD (formation needs only T < ~-42 °C) | .45 | .12 | .90 | med | .016 | not reachable |
| 12 | H081 | Re-analysis of IMOS Perth Canyon for the impact pulse (previously studied by Curtin) | .85 | .20 | .60 | low | .015 | R |
| 13 | H083 (+H101) | OHASISBIO moored hydrophones (impact + implosions) | .20 | .25 | .90 | med | .015 | request |
| 14 | H001 | Nav/beacon/strobe lights in VIIRS DNB, with an airliner positive control | .40 | .15 | .70 | med | .014 | not reachable |
| 15 | H188 | Fallstreak hole/canal cloud from the final descent through supercooled cloud | .35 | .04 | 1.0 | low | .014 | ERA5 pre-screen R |
| 16 | H096 | Implosion sequence on IMS HA01/HA08 (continuous recording) | .15 | .30 | .95 | med | .014 | vDEC |
| 17 | H164 | Ships near the 7th arc from WOD XBT/VOS records (unwitting witnesses) | .70 | .03 | .60 | low | .013 | R |
| 18 | H009 | Contrail-cirrus band **terminating** on the 7th arc in morning imagery | .45 | .08 | .95 | med | .011 | not reachable |
| 19 | H027 | Weather radars in Malaysia/Thailand painting MH370 (altitude from beam elevation) | .15 | .50 | .35 | med | .009 | request |
| 20 | H011 | Engine hot-section 3.7-4 µm hot pixel (VIIRS I4, 375 m) | .40 | .08 | .80 | med | .009 | not reachable |

## Reasoning, grouped

### A. The hydroacoustic cluster on open IMOS data (H097, H105, H095, H082, H081). Cheapest and most testable

* The IMOS loggers are whale-research instruments with nothing to do with aviation. Their **raw** 2014-03-08 files
  are on a public S3 bucket that this workspace can reach. I downloaded one file and parsed its header: 6 kHz
  sampling, 300 s recordings every 900 s, 8-2800 Hz band. The Curtin reader is in the same bucket.
* **Main new point (calc/imos_window.py).** Because of the duty cycle, a direct impact pulse from end points at
  ~33-38°S (the most-searched latitudes) reaches Perth Canyon at ~00:40-00:49 UTC, which falls *in the recording gap*
  (windows 00:35-00:40 and 00:50-00:55). A Perth Canyon null on the impact pulse therefore says almost nothing about
  the southern candidates. It does constrain end points north of ~31°S. The Kimberley logger's windows are offset by
  5 min and cover the ~25°S and ~35-38°S arrivals, so it fills part of the gap (with heavy shelf losses).
* **Implosions (H097) work around the duty cycle.** A sinking wreck with any trapped air or pressure vessels should
  produce a *sequence* of impulses over ~5-40 min as pieces pass ~100 m to ~3 km depth. Implosions convert P·V
  efficiently into sound (1 m³ at 1 km ≈ 1e7 J) and can happen near the SOFAR axis, so they may well be louder at
  range than the surface impact. The ARA San Juan implosion (2017), detected thousands of km away, is the positive
  control for detectability at long range. Several 5-min windows (00:50, 01:05, 01:20 ...) are always covered.
* H105 and H095 are the discriminants that make a detection believable rather than "another 01:34 event". The bubble-
  pulse period gives implosion depth. Depth increasing monotonically with arrival time at 2-10 m/s matches a sinking
  object and matches neither whales nor airguns (fixed depth) nor earthquakes. A 0.1-1 s doublet marks a water-entry
  cavity.
* A clean null across all windows puts an upper bound on the trapped-air volume, which supports a high-energy
  fragmenting impact (already the leading view). That would itself be a modest, publishable constraint.
* Cost: ~1 GB/day per station, plus porting a 127-line MATLAB reader. Days of work.

### B. Local SATCOM-log tests (H045, H046) and the C/No request (H047). No new data needed for the first two

* H045 treats the BFO bias as a thermometer. An OCXO tempco of ~1e-9/K means a 10-30 K equipment-bay temperature
  change gives a 15-50 Hz drift, above the ~5 Hz noise. Published fits assume a constant bias. A Bayesian
  model-comparison test with the local CSV either validates that assumption (it is used in every published track)
  or reveals environmental events. The risk is degeneracy with the kinematics, so priors must be strong. Low info
  per unit, but nearly free.
* H046 is a cheap manoeuvre detector using within-sequence BFO variance.
* H047/H192: the public notes show that the GES log has `Rx Power (dBm)` and `C/No` per burst, but the tables are
  redacted. The 777 HGA is a pair of side-mounted phased arrays, so its gain toward a satellite at 64.5°E depends on
  the aircraft heading and attitude. That gives a heading constraint at each handshake *independent of* BFO, which
  could break the speed/heading degeneracy of BTO/BFO-only fits. The final two bursts would bear on attitude during
  the dive. It costs a formal data request, but it is the strongest unexploited RF lead I can identify.

### C. Contrail and cloud signatures (H005, H209, H009, H188). High information, moderate cost; cheap pre-screen first

* The flight ran at FL350-ish at night through the tropics and subtropics. The Schmidt-Appleman threshold is about
  -42 °C at 238 hPa (calc). Contrail *formation* (H209, young narrow contrails seen in night-time 3.7-11 µm BTD)
  needs only cold air. *Persistence* (H005, H009) also needs ice supersaturation. A contrail is the only plausible way
  to get a **timed track segment** from passive imagery. A contrail band that **terminates** on the 7th arc (H009)
  would locate the fuel-exhaustion point.
* **Cheap first step, data reachable:** run ERA5 (NCAR S3 / Google ARCO) T and RHi along the BTO-consistent track
  families to get the probability of formation and persistence per segment. If the air was warm or dry everywhere,
  the whole cluster is deprioritized for the cost of one afternoon. If not, buy or download the 2014 L1B granules
  (LAADS/CLASS, not reachable from here). The positive control is the contrails of ADS-B-tracked flights in the same
  granules.
* **H188 (fallstreak hole) is the most unconventional high-upside item.** A steep dawn descent through a supercooled
  altocumulus layer would nucleate ice (aircraft-produced ice particles). The resulting hole or canal grows to 10-50 km
  within an hour, after sunrise, which is exactly when geostationary VIS imagery (INSAT-3D 1 km, Meteosat-7 2.5 km)
  starts to be useful. It would be close to a point fix of the end of flight, and the plausibility test is an ERA5
  supercooled-cloud check along the arc at 00:20 UTC (reachable). As far as I know it has never been proposed.

### D. Other acoustic receivers (H084, H083/H101, H096). High value, gated by access

* OHASISBIO (French moored hydrophones near the SOFAR axis in the southern Indian Ocean) is the most attractive
  unexploited receiver geometry. Together with HA01/IMOS it could multilaterate. IMS HA01/HA08 record continuously,
  so they have no duty-cycle gap, but they need vDEC access. Island T-phases (H084) are marginal, and IRIS is blocked
  from here.

### E. Night-time radiometric detection of the aircraft itself (H001, H011). Marginal SNR, decided by a positive control

* The incandescent lighting budget gives a DNB SNR of ~0.3-2, and the engine nozzle in VIIRS I4 gives an estimated
  dTb ~+1 K. Both are marginal. The test is cheap to decide: do *other* airliners with ADS-B tracks in the same
  granules show up? If they don't, rule both out. If they do, the SNPP night pass (~01:30 LT) over the Andaman Sea /
  northern Sumatra region plausibly overlaps the 18:22-19:41 UTC leg, the least constrained part of the route. The
  exact pass time must be computed from historical TLEs (CelesTrak is blocked).

### F. Cheap witnesses and radars (H164, H208, H027)

* H164: WOD XBT casts and VOS reports (WOD reachable) identify ships near the arc on 8 Mar. This is a cheap
  first-pass; any hit becomes a follow-up for logs or witnesses.
* H027: national weather-radar volume scans from the turnback would give independent altitude (from beam elevation)
  and speed. That is relevant because military-radar altitudes are considered unreliable. The C-band link budget
  gives SNR ≈ 20-27 dB at 200-300 km (calc), so detectability is not the issue; whether the archive was retained is.

## Cheap, high-upside "lottery tickets" just outside the top 20

* **H063** Other L-band GEO satellites (Thuraya-3 at 98.5°E, Inmarsat-4F1) receiving the SDU bursts. A second-satellite
  TDOA/FDOA would collapse each arc to a point. The cost is an inquiry to the operators. Plausibility is low because
  captures were probably not retained.
* **H053** Experimental space ADS-B receivers (PROBA-V/DLR, GOMX-1). A single email-level inquiry. Decisive if the
  transponder was briefly re-enabled.
* **H120** Landsat index check on GCP for any open-ocean scenes near the arc (minutes of work, expected null).
* **H007** CALIPSO track intersections with the candidate tracks (a geometric pre-check, cheap).
* **H207** Aircraft-triggered lightning while crossing equatorial convection (~20:00-21:30 UTC): a timed fix with very
  low prior probability.

## What not to spend time on (quantitatively ruled out; see `magnitude` fields)

Infrasound from the impact (≤1e-3 Pa vs 1e-2 Pa noise), seismic body waves (M≈0.5-1.8), DART/tide gauges, ELT
(skin depth 1.2 cm), cloud radars (Ze below threshold; CloudSat was daytime-only), OMI NO2 (100× below), halon
(+7.5e-6 ppt), GRACE/Swarm/magnetics, ASCAT/passive-microwave slick detection (area ≪ footprint), MWA/ASKAP passive
radar (beyond the radio horizon), TRMM LIS strobes (~100× below), and WSPR (link budget; no blind positive control).
