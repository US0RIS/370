# E12 — Direct examination of the VIIRS DNB candidate light: results (2026-12-21)

**Data used:** NOAA operational IDPS VIIRS DNB SDR radiances (`SVDNB_npp_d20140307_t1854027_..._noaa_ops`), as
EOG-processed cloud-optimised GeoTIFFs on a 15″ grid (`s3://globalnightlight/201403/`, World Bank "Light Every Night";
open, no login). **Deviation from PLAN.md:** this is a *gridded resample* of the operational SDR, not the NASA
Collection-2 L1B swath. Pixel-level morphology, detector number, and bow-tie and artefact tests (steps 1 and 5)
still need the L1B (Earthdata token). Radiance and SNR are directly comparable.

## Step 1–2: the light (`quicklook.py`)
* A source at 5.3665–5.3706°N, 94.1312°E (two grid cells), peak **0.749 nW cm⁻² sr⁻¹**, background 0.042, robust σ 0.061 →
  **SNR ≈ 11.6** (12.0 with the census detector). The brightest point within 50 km by a factor of 2.5.
  **Reproduced:** matches Ulich & Bodin's 0.74 above background and 11.3σ. The light is a real, significant
  feature in NOAA's own operational data.

## Step 4: false-positive census (`census.py`, `census.json`)
Detector: 41×41-cell running median and MAD; 3×3 local maxima with z ≥ 6; connected area ≤ 12 cells; open sea ≥ 10 km from
Natural Earth land; box 2–9°N, 90–97°E; 24 granules covering the site on 1–14 March.
* 7 March granule: 153 point detections. **47 with z ≥ z_cand (12.0)** across 556,000 km² of open sea, i.e. 0.85 per 10⁴ km².
* Nights from 10 March on are moonlit (moon past first quarter), and detections jump to 700–6,500 per night.
  For comparability, the census uses only the dark nights, 1–8 March.

## Step 4b: is the light more likely MH370 than a chance light? (`likelihood_ratio.py`, `likelihood_ratio.json`)
* Aircraft: apparent (sea-level, parallax-shifted) positions at 18:55:37 of the 4502 SATCOM-consistent samples
  from the E05 route-family Monte Carlo. Their density at the candidate is
  f ≈ 8.2e-05 km⁻² with a uniform turn-time prior (18:30–18:42), rising to 2.7e-04 km⁻² if the turn start is
  tightly constrained to 18:36:39 ± 60 s (the Ulich–Bodin BFO-sawtooth argument).
* Chance lights with z ≥ 12 near the candidate: λ ≈ 6.4e-05 km⁻² (7 March, within 100 km) to
  2.6e-04 km⁻² (dark nights 1–8 March, within 100 km).
* **Likelihood ratio LR = P(detectable) × f / λ ≈ P(detectable) × (0.3 to 4).** With P(detectable) ≤ 1 (lights on, viewing
  geometry), the light alone shifts the odds for "this route" by at most a factor of a few. It is consistent with
  MH370, but **it is not strong evidence**. The kinematically allowed band (95% region, 13881 km²) contained
  5 point detections on 7 March. The candidate is the only one with z ≥ 12; the others are two 2-cell
  sources at z 9.6 and 11.0. This agrees with the authors' "two candidate lights".
* Caveats: λ depends on the detector and threshold, on whether persistent (repeat-night) lights are excluded, and on
  spatial clustering of fishing fleets. f depends on the route-family prior; it does not include trajectories outside
  the Ulich–Bodin family, which would lower f. P(detectable) is not estimated: positive controls (other airliners,
  9M-MRO on 2 and 6 March) need ADS-B for those flights, which is not in the repo.

## Status
The light is **reproduced**. Its identification as MH370 remains a **candidate**, with a quantified, modest
evidential weight. Pending (needs the Earthdata L1B): pixel morphology and artefact tests, and positive controls.

## Update (Round 3, E15): measured detectability
E15 measured detection rates for airliners in VIIRS DNB against ADS-B truth (2,611 aircraft, 2024–25; the 2014 same-night check of 0/7 is consistent with these rates).
- **Rates:** B777s are detected 29% of the time overall and 23.7% on SNPP. False-positive rates are 0.4–1.1%.
- **P(detectable) at the candidate geometry and brightness:** 26.5% [20.6, 32.3].
- **Terminology correction:** the quantity "P_det·f/λ" in this README is the *odds* that the light is MH370 rather than chance, not a likelihood ratio. Its range is 0.019–1.41.
- **Likelihood ratio** for "the route passed through this pixel" is 1 + P_det·f/λ = 1.02–2.41: weak to modest evidence.
- **Parallax** is confirmed empirically: the apparent shift is h·tan(VZA) away from the satellite, with slope 1.005.
