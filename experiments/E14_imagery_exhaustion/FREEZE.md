# E14 pre-registration (frozen 2026-12-21, before any F15 OLS `tir`/`vis`/`flag` pixel of 7 March 2014 was opened)

State at freeze: only the F15 `samples` (swath geometry) and `li` (lunar illuminance model) layers and the STAC json
metadata of the 2014-03-07 F15 orbits have been read (timing work). No F15 thermal or visible radiance from any 2014
date has been displayed or analysed. F15 timing is from the SSM/I FCDR ephemeris (`f15_ephemeris_ssmi.py`).

## G1. F15 OLS thermal young-contrail test at the F15 scan time (~20:3x UTC, orbit file F15201403072006)
* Data: `F152014/F15201403072006.night.OIS.tir.co.tif` (EOG 30-arcsec grid of the OLS smooth TIR, 10.5-12.6 um).
  Negative-control orbits: the F15 orbit covering the same place on 2014-03-05, -06, -08, -09 (nearest repeat).
* Aircraft hypotheses: E02 LNAV/CTT/CTH posterior samples (mode weights from `combined_summary.json`), positions at
  each sample's own F15 scan time (`f15_coverage.py`), heading = sample heading on that leg.
* Statistic: for each sample, a line segment of length L = 15 km ending at the scan-time position and extending
  backwards along the reciprocal heading (the contrail lies behind the aircraft). Filter value
  f = mean(TIR on the segment, 1 grid cell wide) - mean(TIR in two parallel flanking bands 3-6 km either side).
  Normalisation: z = (f - mu0)/sd0 with mu0, sd0 from >= 20,000 random segments (random position within the same
  orbit, open ocean, latitude 15S-15N, random heading) — this includes clouds and is the look-elsewhere null.
  Global statistic: **Zmin = minimum z over all posterior samples imaged**, with its p-value from the null distribution of the
  minimum over the same number of effectively independent segments (computed by applying the identical
  procedure to the posterior sample set shifted by random offsets of 300-1500 km within the orbit, >= 500 shifts).
* Detection threshold: p < 0.01 (shift null). Anything below threshold is reported as "no detection".
* A detection is only a CANDIDATE. It must additionally: (a) be absent from the negative-control orbits at the same
  place, (b) have orientation within +/-20 deg of the sample heading, (c) not lie on a cloud edge (TIR gradient
  across the segment less than the 95th percentile of the null), (d) survive inspection of the `vis` layer
  (no linear cloud feature in vis).
* Physical prior (stated now): E03/E11 say contrail formation at the corridor's flight levels was marginal
  (only FL >= ~380) and the OLS smooth pixel (2.7 km) dilutes a 100-m-wide young contrail by ~25x, so the expected
  detection probability is a few percent. A null result is therefore WEAK evidence, and is reported with an
  injection-measured detection probability: synthetic contrails (width 0.1-1 km, optical depth 0.3, Delta-T
  0.5-3 K at 2.7 km pixel scale, length 15 km) injected into the real image at random posterior positions.

## G2. F15 OLS visible point-source test (aircraft lights) on the same orbit
* E11 estimate: SNR <= 0.01 for a 777's lights in OLS PMT data. Test run for completeness only.
* Statistic: within 30 km of each posterior scan-time position, maximum of vis after subtracting a 21x21-cell running
  median, in units of a robust sigma (MAD) of the same orbit's open-ocean pixels at 15S-15N. Threshold 6 sigma,
  look-elsewhere via the same shift null as G1 (p < 0.01). Candidates must be absent on the control nights.

## G3. Cloud context (descriptive, no threshold)
* TIR brightness at the posterior scan-time positions (median, 5-95 %), fraction colder than 260 K (deep/mid cloud,
  which would hide a contrail or lights from view), to state how much of the posterior was observable at all.

## G4. Geostationary / other imagery (GridSat-B1, any other source found)
* Descriptive only (cloud context at the aircraft positions). No aircraft-detection claims will be made from
  >= 4 km geostationary pixels; any "feature" seen there is reported as unvalidated.

## G5. NOAA-18 AVHRR (HRPT, BoM/IMOS GHRSST L3U, 0.02 deg) 20:43-21:00 UTC pass — added 2026-12-21 BEFORE any
## L3U pixel image near the posterior was displayed (only swath extent, per-row scan times and the clear-pixel
## fraction at the posterior positions had been computed, `avhrr_l3u_coverage.py`)
* Data: `20140307204315-ABOM-L3U_GHRSST-SSTskin-AVHRR18_D-Des-v02.0-fv02.0.nc`. Only SST (clear-sky) and its mask are
  available, not radiances. A young contrail would appear as a LINEAR CLOUD-FLAGGED (masked) feature in otherwise clear sky.
* Positions: E02 LNAV/CTT/CTH samples at their own scan time (row-wise scan time from sst_dtime), heading from the
  sample's leg.
* Statistic: for each imaged sample, the masked fraction m_seg on a 15-km segment behind the aircraft (0.02 deg cells)
  minus the masked fraction m_fl in flanking bands 3-6 km either side; d = m_seg - m_fl. Global statistic D = max d over
  samples. Null: the same statistic for the sample set shifted by 300-1500 km in random directions within the same
  pass (>= 500 shifts, both shifted positions inside the swath). Threshold p < 0.01.
* Additional candidate requirements as in G1 (a: absent on the NOAA-18 descending passes of 6 and 8 March at the same
  place; b: orientation within +/-20 deg of heading; d: not part of a larger cloud edge, m_fl <= 0.2).
* Known limitation stated in advance: a sub-pixel (≤ 1 km wide) young contrail may not trip the BoM cloud mask;
  the test can only detect contrails thick or wide enough to be flagged. Result reported with that caveat.
