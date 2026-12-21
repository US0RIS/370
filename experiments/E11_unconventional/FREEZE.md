# E11 pre-registration (frozen 2026-12-21, before any target-window imagery was seen)

No target-window imagery has been opened by this project. The data below are blocked (Earthdata token or NCEI order).
These rules are fixed now so that the first look cannot tune them.

## F1. VIIRS I5 young-contrail test of the 18:55:37 DNB pixel (needs Earthdata token)
* Data: VNP02IMG + VNP03IMG, granules A2014066.1848, .1854, .1900 (collection 5200). Control granules: the same
  granule times on 2014-03-05, -06, -09, -10 (same orbit geometry within ±1 day of repeat is not exact; use the granule
  that covers 5.37N 94.13E on each night).
* Statistic: along-line matched filter on I5 (11.45 um) brightness temperature. Lines of length 20 km starting at the
  parallax-corrected pixel (5.3572N 94.2083E), oriented along headings 0-359 deg in 2 deg steps; filter = mean BT inside a
  375 m-wide line minus mean BT of two flanking 1.5 km bands. S = minimum over headings of the filter value divided by
  its empirical standard deviation over 10,000 random line placements within 200 km of the pixel in the same granule.
* Detection threshold: S <= -4.5 (look-elsewhere included through the random placements and the 180 headings).
  Positive control: the same statistic on contrails of airliners visible in the same granules (any linear cold
  feature co-located with a DNB moving point source); if no control contrail exists in any granule of the night the
  test is reported as uninformative, not negative.
* Interpretation fixed in advance: a detection oriented within ±30 deg of the reciprocal of the hypothesised heading
  supports the pixel AND implies FL >= ~380 (E03); a null is uninformative about the pixel if FL < 380 (E03: no
  formation at FL340-360 there).

## F2. DMSP OLS thermal young-contrail search at ~22:24 UTC (needs NCEI DMSP OLS orbital data)
* Data: the OLS smooth (2.7 km) TIR orbit covering 17-26S, 88-95E between 22:15 and 22:35 UTC on 2014-03-07
  (satellite F16/F17/F18 to be identified from the archive; IMERG SSMIS timing in `spaceradar/dmsp_detail.py`).
* Statistic: for each E02 posterior sample, the aircraft position at the OLS scan time t_s of that location and the
  backward track over 0-60 s; matched-filter BT depression along that 15 km segment vs flanking pixels, normalised
  by the same filter's distribution over 10,000 random segments in the same orbit at the same latitude band.
  Global statistic: posterior-weighted maximum of -z. Threshold: p < 0.01 against the random-segment null
  (look-elsewhere over the posterior included by construction).
* Controls: injection of synthetic 15 km x 100 m contrails (optical depth 0.3-1) into the real orbit to measure
  detection probability before reading the posterior windows.

## F3. TRMM PR 1C21 on the northern ring branch (lowest priority; only if PPS access is granted for other reasons)
* Orbit covering 22:48-22:56 UTC 2014-03-07 over 8-22N 97-101E. Statistic: any range gate between 9 and 12.5 km
  altitude with Ze >= 20 dBZ, isolated (no echo >= 17 dBZ within ±1 km vertically and ±2 rays), outside rain-flagged
  rays. Background: the same statistic over the whole orbit's clear-air rays.
