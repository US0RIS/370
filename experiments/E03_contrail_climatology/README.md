# E03 — Could MH370 have produced contrails along the southern corridor? (ERA5, Schmidt–Appleman)

**Question.** Several proposed detection methods (split-window contrail search in MODIS/VIIRS/AVHRR,
low-sun-angle contrail shadows, contrail-induced cirrus) assume MH370 left a contrail. Was that
physically possible on 7–8 March 2014 along 85–105°E?

**Data.** ERA5 hourly pressure-level T and R (0.25°), NSF-NCAR ds633.0 mirror `s3://nsf-ncar-era5`
(fetched by `src/fetch_era5.py`; regional subset in `data/cache/`, not committed).

**Method.** Schmidt–Appleman criterion (Schumann 1996), EI_H2O = 1.25, Q = 43.2 MJ/kg, overall
propulsion efficiency η ∈ {0.28, 0.32, 0.38} (Trent 892 class ≈ 0.3). ERA5 R converted to vapour
pressure with the ECMWF mixed-phase saturation convention. Persistence requires RHi ≥ 100 %.
Fraction of 0.25° cells meeting each condition, by latitude band, lon 85–105°E. Code: `run.py`,
`src/contrail.py`. Output: `band_fractions.csv`, `figures/E03_contrail_maps.png`.

**Result (21 UTC, η = 0.32; formation / persistent fraction).**

| level | 5–25°N | 5°S–5°N | 20–5°S | 30–20°S | 35–30°S | 40–35°S | 45–40°S |
|---|---|---|---|---|---|---|---|
| 250 hPa (≈FL340) | 0/0 | 0/0 | 0/0 | 0/0 | .04/0 | .91/.15 | .75/.05 |
| 225 hPa (≈FL360) | 0/0 | 0/0 | 0/0 | 0/0 | .14/0 | .75/0 | .54/0 |
| 200 hPa (≈FL390) | .95/.01 | 1.0/.08 | 1.0/.05 | 1.0/0 | .97/0 | .54/0 | .13/0 |

Results are stable over 15–02 UTC (see CSV) and across η.

**Interpretation.**
1. At FL340–FL360 the tropical/subtropical upper troposphere was too warm: **no contrail could form
   north of ~35°S**. A null result from any contrail search north of 35°S therefore carries *no*
   information about MH370's presence if it cruised at ≤ FL360.
2. At FL390+ short-lived contrails form almost everywhere north of 35°S, but the air was strongly
   ice-subsaturated (persistent fraction ≤ 8 %). Contrails would have lived seconds to a few minutes:
   detectable only if an imager passed within minutes and resolved a ~sub-km, few-tens-of-km trail.
3. Persistent contrails are possible only in a minority (≈5–15 %) of cells south of 35°S at 250 hPa.
4. At the Ulich & Bodin VIIRS-DNB candidate (5.369°N, 94.129°E, 18:55 UTC): contrail formation only at
   200 hPa, non-persistent (RHi 24 %). A contrail cannot independently confirm or refute that pixel.

**Implication.** Contrail-based searches are physically futile for most of the corridor unless the
aircraft flew ≥ FL390. Conversely, *if* a contrail were found north of 35°S it would imply FL ≳ 380 —
an altitude constraint. Status: **negative/limiting result (reproducible)**. Caveats: ERA5 humidity
in the upper troposphere has known biases (RHi under-estimation in ISSRs); ERA5 0.25° cannot resolve
small ISSR patches. These would raise the persistent fraction modestly, not the formation fraction,
which is controlled by temperature (ERA5 T bias at 200–250 hPa ≲ 1 K).
