# E12 — Direct examination of the VIIRS DNB candidate (pre-registered; blocked on the Earthdata token)

Status: **not started — blocked** (LAADS needs an Earthdata bearer token; see docs/EARTHDATA_ACCESS.md).
Written on 2026-12-21, before any original imagery was seen.

## Hypotheses
- H1: the 18:55:37 UTC 7 Mar 2014 DNB feature at 5.3686N 94.1292E is MH370.
- H0: it is an unrelated source: an unlisted vessel, another aircraft, a particle hit or detector artefact, or a noise tail.

## Fixed analysis steps (decided before the data are opened)
1. Read VNP02DNB/VNP03DNB granule(s) covering 18:55:37. Find the pixel(s) nearest the published location.
   Report radiance, quality flags, detector number, scan and frame, view zenith and azimuth, and lunar illumination.
2. Noise: robust sigma (MAD) of radiance in an annulus of 5–30 px over open sea, masking the 3x3 around the
   candidate. Report the peak SNR and the 2-pixel summed SNR.
3. Positive controls: the 8 airliners named by the authors (ADS-B positions from the sladen compilation are
   independent of the imagery). Record their detected or not-detected status and SNR against type, heading
   relative to the satellite, and view zenith. 9M-MRO on 2 and 6 March as further positive controls.
4. False-positive census (look-elsewhere): count isolated pixels with SNR at or above the candidate's in open
   sea (more than 20 km from land and from any ADS-B aircraft within ±3 min) inside
   (a) the same granule, (b) the same region on 1–14 Mar 2014 (all nights), and (c) the kinematically allowed
   region at 18:55:37. The allowed region is the set of positions reachable from the 18:22 radar fix that also
   satisfy the 18:25–18:40 BTO/BFO (E05 sensitivity.py, SATCOM chi² < 21). Report the expected number of
   chance sources inside the allowed region.
5. Artefact tests: single-detector or single-sample morphology; the same detector in adjacent scans;
   bow-tie aggregation zone; whether the location matches the radiation-hit statistics for that orbit position.
6. Decision rule (fixed now): the candidate is rated *supported* only if
   (i) the expected number of chance sources of at least that SNR within the allowed region is below 0.05,
   (ii) no artefact signature is found, and (iii) it is absent on the same-location passes on 6 and 8 March.
   Otherwise it is rated *unresolved* or *disfavoured*.
