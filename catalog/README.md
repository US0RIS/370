# MH370 signal-mechanism catalog

`hypotheses.yaml` lists **209** physical mechanisms by which MH370's flight, fuel exhaustion, descent, impact, sinking,
seabed residence or debris could have left a signal in some instrument that was operating in March 2014. It covers
optics, thermal IR, microwave, radar, RF emissions, acoustics (air, water, ground), ocean-surface effects, chemistry,
biology, magnetics/gravity, debris drift and crowd or non-aviation sensors. Many entries are kept **as quantitative
rule-outs**, so that nobody has to work them out again.

## Files

| file | purpose |
|---|---|
| `hypotheses.yaml` | the catalog. It is **generated**, so don't edit it by hand |
| `calc/entries_[a-e].py` | the source data for the entries, in short form (a: cruise optics/thermal and radar; b: RF and in-flight geophysics; c: descent, impact, sinking, seabed; d: ocean surface, debris, biology, chemistry; e: crowd, unconventional and supporting) |
| `calc/common.py` | shared archive-access notes and instrument lists (with launch/failure dates) |
| `calc/build_catalog.py` | expands the entries, assigns IDs, resolves `H@key` cross-references, validates fields and writes `hypotheses.yaml` + `calc/ranking.csv` |
| `calc/magnitudes.py` | order-of-magnitude budgets used throughout (impact energy, acoustic source and received levels, implosion energy, infrasound scaling, light budgets vs VIIRS DNB, IR hot-spot, Schmidt-Appleman threshold, cloud-radar Ze, weather-radar SNR, ELT skin depth, NOx/halon dilution, slick areas, magnetic/gravity anomalies) |
| `calc/imos_window.py` | arrival-time windows of an impact pulse at the IMOS Perth Canyon/Kimberley loggers compared with their 300 s / 900 s recording schedules |
| `calc/ranking.csv` | all entries sorted by expected information value per unit cost |
| `top20.md` | the ranked shortlist, with reasoning |

Rebuild with `python3 catalog/calc/build_catalog.py`. IDs are assigned in file order, so adding entries in the middle
renumbers the ones after them. Refer to other entries with `H@key`, never with a literal ID.

## Schema (one record per mechanism)

| field | meaning |
|---|---|
| `id` | H001... (sequential) |
| `name` | short unique name |
| `phase` | `cruise` / `descent` / `impact` / `sinking` / `seabed` / `debris` / `RF` / `other` |
| `physics` | 2-4 sentences on the mechanism |
| `magnitude` | order-of-magnitude numbers with a short derivation. **Everything is an estimate unless it is marked as published/reported.** `(calc)` means the number comes from `calc/magnitudes.py` or `calc/imos_window.py` |
| `candidate_instruments` | list. Entries starting `NOT:` are instruments that are often assumed but were *not* operating |
| `operating_march_2014` | which of those instruments actually existed and worked then. Dates are from memory unless marked verified. `verify` marks dates I'm unsure of |
| `archive_access` | host/URL if known. `REACHABLE` means a listing or download from this workspace succeeded on 2026-12-21. `BLOCKED` / `not on allowed hosts` as tested or as known from the allowed-host list |
| `background` | the main interference or false-alarm sources |
| `discriminants` | what would separate a real MH370 signal from the background |
| `experiment` | a concrete computational test |
| `positive_control` | a known event to validate the method on |
| `implication_positive` / `implication_negative` | what a detection, or a clean null, would tell us about location or timing |
| `feasibility_score` (0-1) | probability that this project can get the data and run the test (access, format, tooling). Reachable open data scores high, data held by agencies or companies scores low |
| `plausibility_score` (0-1) | probability that a signal from MH370 **physically existed above the instrument's noise, and was recorded, archived and co-located in space and time**. Coverage/geometry and duty cycles are included |
| `info_value_score` (0-1) | how much a positive result would shrink the location or timing uncertainty, relative to what BTO/BFO + drift already give (1 = point fix at the end of flight) |
| `cost` | `low` (days, open data or local), `med` (weeks, or data purchase/request), `high` (months, or institutional/legal access) |
| `status` | `untested`, `ruled_out_quantitatively` (the numbers in `magnitude` show the signal is below threshold or the instrument wasn't there), or `previously_studied` |
| `status_reference` | required for `previously_studied`. References are cited from memory; anything uncertain is marked `verify`. No URLs are invented |
| `notes` | caveats |
| `eiv_per_cost` | computed ranking score (below) |
| `supporting_dataset` | `true` for entries that are resources for other tests (ERA5, radiosondes, drifters) rather than MH370 signals |

## Scoring

```
eiv_per_cost = feasibility * plausibility * info_value * novelty / cost_weight
novelty      = 1.0 (untested), 0.15 (previously_studied: marginal value of re-analysis), 0.02 (ruled_out_quantitatively)
             x 0.3 for supporting datasets
cost_weight  = 1 (low), 3 (med), 10 (high)
```

How to read it: the product f·p·i is roughly the expected information gain if we attempt the test. Dividing by cost
gives information per unit effort. The scores are subjective priors, written down so they can be argued with and
changed. They are not measurements. In particular, `plausibility` for the acoustic entries depends on the acoustic
efficiency of a water impact and on the coupling into the SOFAR channel, and both are uncertain by 1-2 orders of
magnitude.

## Conventions and caveats

* Times are UTC. "Arc 7" means the 00:19 BTO ring. Default end-of-flight mass ~1.74e5 kg (≈ZFW, estimate) and
  impact speed 150-250 m/s (from the published final-BFO descent-rate interpretation).
* Cargo facts (≈221 kg Li-ion batteries, ≈4.5 t mangosteens) are as reported from the public manifest; they are
  labelled that way where used.
* Instrument status traps checked in this catalog: Sentinel-1A (3 Apr 2014), ALOS-2 (May 2014), SPOT-7 (Jun 2014),
  WorldView-3 (Aug 2014), RapidScat (Sep 2014), Himawari-8 (Oct 2014), DMSP F19 and SSMIS F19 (3 Apr 2014),
  TDS-1 GNSS-R (Jul 2014), OCO-2 (Jul 2014) were **not** available. OSCAT failed 20 Feb 2014. Jason-1 ended Jul 2013.
  GOCE re-entered Nov 2013. CloudSat was in daylight-only operation. GPM core had just launched (27 Feb 2014) and was
  in checkout. IMS HA04 Crozet is believed not yet operational (verify).
* Verified on 2026-12-21 from this workspace: IMOS passive-acoustic raw data for Perth Canyon (deployment 3376) and
  Kimberley (3250) exist on `s3://imos-data` for 7-9 Mar 2014. File headers show 6 kHz sampling, 300 s recordings
  every 900 s, a band of 8-2800 Hz, and recording windows offset by 5 min between the two sites. The Curtin MATLAB
  reader is in the same bucket (`IMOS/ANMN/Acoustic/code/`). Also reachable: GridSat-B1, PATMOS-x, ERA5 (NCAR S3 and
  Google ARCO), the World Ocean Database, the Argo GDAC sandbox, and the Landsat GCP archive. **Not** reachable: the
  2014 VIIRS SDR on AWS (`noaa-nesdis-snpp-pds` only has 2023+), LAADS, NOAA CLASS/NCEI, IRIS, wspr.live and the Argo
  IFREMER GDAC.
