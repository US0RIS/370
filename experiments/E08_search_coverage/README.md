# E08 — What fraction of the trajectory posterior did the 2014–17 sonar search cover?

**Data.** AusSeabed L3 5 m mosaics of the Phase-2 underwater search: DHJ SAS, Fugro AUV, Fugro deep-tow,
Go Phoenix SAS (`s3://ausseabed-public-bathymetry/L3/*_5m/*_WGS84.tif`, public, Geoscience Australia).
Read remotely at the 64× overview (~350 m). Union mask on a 0.005° grid (`coverage.py` →
`coverage_mask_0p005.npz`). **Not included:** Ocean Infinity 2018 (Seabed Constructor, ~112,000 km² mostly
north of ~35.6°S) and the 2025–26 Ocean Infinity search. No public coverage files were found for either.

**Control.** The union area is **122,241 km²**, against the published ≈120,000 km² for the 2014–17 search. ✔

**Method** (`fold.py`). E02 evidence-weighted 00:19:37 end points (20,000 samples), then a descent
displacement drawn uniformly in a disc of radius R (10, 20, 40 NM), then a check against the coverage mask.
A Bayesian update for the search null with detection probability POD ∈ {0.7, 0.9, 0.95} inside coverage.

**Results** (with the 23:14 BFO; without it, coverage fractions are ~6–9 points lower).

| descent radius | fraction of posterior inside 2014–17 coverage | P(outside | not found), POD 0.9 |
|---|---|---|---|
| 10 NM | 0.88 | 0.58 |
| 20 NM | 0.84 | 0.66 |
| 40 NM | 0.71 | 0.80 |

After the null (R = 20 NM, POD 0.9), the latitude posterior becomes bimodal. 95 % interval 40.8–28.8°S;
median 35.5°S. Mass moves to **north of ~33°S** (much of which Ocean Infinity covered in 2018; not modelled)
and **south of ~39.5°S**. Figure: `figures/E08_coverage_fold.png`.

**VIIRS-pixel end point** (E05 / Ulich & Bodin, 37.36°S 89.53°E). Discs of radius 5, 10, 20 and 30 NM around
it are **100 % inside** the 2014–17 sonar coverage; 40 NM → 98 %; 60 NM → 76 %. **Implication:** if the pixel
hypothesis and a constant-track continuation are right, then either (a) the 2014–17 sonar missed the wreck
inside its coverage (the hypothesis' likelihood is scaled by 1−POD ≈ 0.05–0.3), or (b) the aircraft glided
> 40 NM after fuel exhaustion (needs a pilot, and is in tension with the final BFOs, which indicate a steep
descent at 00:19:37), or (c) coverage has fine-scale holes below this mask's ~350 m resolution (terrain
shadows, steep slopes, data gaps). (c) tested (`holes_pixel_end.py`): at 4× overview (~20 m), sampled on a ~185 m grid, coverage inside 5, 10, 20 and 30 NM is **100 %**. Fugro deep-tow alone covers 98 % of the surrounding 60×60 NM box. So no hole larger than ~0.2 km exists there; only sub-200 m gaps and terrain-shadow POD losses remain.

**Status:** reproducible negative-evidence quantification. Strongest caveats: OI 2018 coverage is missing,
POD is assumed uniform (in reality it is lower on rough terrain), and the E02 prior has no fuel likelihood.
