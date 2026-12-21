# E17: Overlooked evidence, round 3 (workstream C): re-ranking the 209 mechanisms by what is obtainable *now*, plus data-level tests

**Question.** Which catalog mechanisms still offer (i) original 7–8 March 2014 observations that are actually obtainable from this
environment (checked, not assumed), (ii) a possible independent position, timing or exclusion constraint, and (iii) have not already been worked
through here? For the feasible ones: pre-register (`FREEZE.md`), measure sensitivity and background, run positive controls, then run the test.

## Results, classified
| # | mechanism (catalog) | data (registry) | class | headline |
|---|---|---|---|---|
| M1 | Impact / implosion at a **new open hydroacoustic receiver: IMOS Portland 3274** (H081/H097/H095/H105) | D055, never used before | **negative (pre-registered), sensitivity-limited** | p = 1.0 for S_I and S_M; no candidate in any window for 31–41 S. SEL50 110–113 dB; central-case source ~40 dB below it. The 05:03 positive control was not recovered (inconclusive, as pre-registered). Closes the last open IMOS dataset |
| M2a | **Ship witnesses in the original GTS stream** (H164) | D056 (GDAS dumps), new | **negative** | 69 ship reports along the route window: none within 100 km of any posterior position (closest 198 km); no ship within 1,222 km of any end point |
| M2b | **Known-position airliners during the satellite windows** (H185/H018; workstream 2/6) | D056 | **established resource (not MH370 evidence)** | AFZA02 (FL360) in the Andaman Sea during VIIRS 18:49–19:10 and MODIS 19:01–19:08; AFZA03 at 35 S 93.5 E (MODIS); AU0033 at 44.8 S 94.2 E plus 9 more during DMSP 22:22–22:27. These are positive controls for B6/B11/B12 and the F16/F17 pipeline. LH779 flew the Penang–MEKAR corridor 25–35 min ahead of MH370 |
| M2c | **Observed upper-air humidity** (H183) | D056 (adpupa) | **established (supporting)** | Cocos 8 Mar 00Z: RHi 9–21 % at 300–194 hPa, Learmonth 8–17 %, Perth 7 Mar 12Z ice-supersaturated (99–115 %). Confirms the ERA5-based E03/E11 picture with observations: no persistent contrails on the tropical/subtropical route |
| M4 | **IMS hydroacoustic HA01/HA08 and infrasound IS04/IS06/IS52** via EarthScope (H079/H080/H086/H096/H070) | D057 | **inaccessible (verified)** | Metadata are listed, but dataselect returns **HTTP 204 (no data)** for H01, H08, I04, I06 on 8 Mar 2014 (and on 2005 and 2020 test dates). IS52 is served only from early April 2014 |
| M3 | DART (H088), GNSS TEC (H092), island-proximity engine noise (H069/H070) | — | **ruled out quantitatively** | DART ≤ 0.3 mm vs ~1 mm noise (an upper bound); TEC ≤ 1e-3 vs 0.02 TECU; Cocos closest approach median 415–457 km |
| — | Lightning, weather radar, SuperDARN, WSPR, Movebank, OHASISBIO, AAD/IWC-SORP recorders, NDBC, GNSS archives | — | **inaccessible (blocked hosts, exact list below)** | — |

**No new empirical constraint on MH370's location came out of this round.** Every test that could be run on reachable 2014 data was null
(M1, M2a) or produced supporting and validation resources (M2b, M2c). Every channel with high information value is blocked by access, not by physics.

## Re-ranking (`rerank.py` → `rerank.csv`, all 209 entries)
score = obtainable_now × info_value × max(plausibility, 0.02) × (1 − investigated). Low plausibility is kept above a floor, so that
independently verifiable long shots stay visible. The obtainable-now verdicts are the ones verified in E06/E11/E17 and the access log.

**Obtainable now, not yet exhausted (the remaining cheap work):**
1. **H100 / H098: sinking implosions as T-phases on island seismometers, 00:20–02:00.** Raw data are open on EarthScope. The E04b stack can be
   extended in time and with unused stations: G.PAF (Kerguelen), G.CRZF (Crozet), AU.MAW, G.DRV, II.PALK, II.MSEY, GE.HMDM/KAAM, IN.MNC.
   Plausibility is low (0.05–0.1), but a detection would be independently verifiable. Cost: low.
2. **H045 / H046: SDU OCXO drift and BFO scatter** (local data). Gives a manoeuvre/timing indicator, not a position.
3. **H047 / H192: Rx power / C/N0.** Needs the antenna pattern (E07).
4. **H183 / H184 extension:** use the GDAS radiosonde, AMDAR and COSMIC data to constrain contrail formation along every posterior path at 22:24, before the
   F16/F17 OLS examination. This is a direct input to the pre-registered OLS contrail test.
5. **H150 / H151 / H138 / H139:** drift statistics (supporting; partly done elsewhere).
6. **H120: Landsat over the arc.** The scene list exists. Plausibility 0.02, but verifiable; check for open-ocean acquisitions on the arc 8–20 Mar.

**High information value, blocked by access (what an approval or request would unlock), in order of value × plausibility:**
| mechanism | what is needed |
|---|---|
| H096/H079/H080: IMS HA01/HA08 continuous hydroacoustics (no duty cycle) | CTBTO vDEC account (institutional); EarthScope does not serve them (HTTP 204) |
| H005/H209/H001/H011: VIIRS/MODIS 18:49–19:10 (DNB, I5, BTD) with the M2b airliners as controls | free Earthdata token for `ladsweb.modaps.eosdis.nasa.gov` |
| H002/H209: DMSP OLS 22:22–22:27 | NOAA NCEI order (pending with the user) |
| H083/H101: OHASISBIO moorings | `www.seanoe.org` / IUEM request |
| H179: AAD / IWC-SORP 2014 Kerguelen and Casey recorders | `data.aad.gov.au` |
| H063: second-satellite L-band captures | operators (proprietary) |
| H027/H028: weather-radar volume scans 18:22–19:41 | BMKG / TMD / IMD (agency) |
| H060: WSPR spots (a falsification test, to replicate the pre-registered design) | `www.wsprnet.org` or `db1.wspr.live` |
| H207: lightning strokes | `wwlln.net` or a commercial network |

## Also in this folder
* `proximity/island_proximity.py`: closest approach of the posterior to Cocos, Christmas I., Diego Garcia, HA01 and IS04.
* `update_catalog.py`: the status/status_note edits made to `catalog/hypotheses.yaml` (YAML validated).

## Blocked hosts (proxy connect_rejected, HTTP 403; one probe each)
`data.aad.gov.au`, `www.seanoe.org`, `www.ndbc.noaa.gov`, `gnss.ga.gov.au`, `data.gnss.ga.gov.au`, `gage-data.earthscope.org`,
`data.unavco.org`, `cddis.nasa.gov`, `www.movebank.org`, `oceandata.sci.gsfc.nasa.gov`, `auspass.edu.au`, `ws.resif.fr`, `superdarn.ca`,
`www.wsprnet.org`, `wspr.live`, `www.ioc-sealevelmonitoring.org`, `www.nsmc.org.cn`, `www.mosdac.gov.in`, `weather.is.kochi-u.ac.jp`,
`www.bom.gov.au`, `www.ncei.noaa.gov`, `psl.noaa.gov`, `downloads.psl.noaa.gov`, `www.ngdc.noaa.gov`.
Reachable but holding no data for the target: `service.earthscope.org` (IMS waveforms HTTP 204), `imos-data/PAPOR/3275` (empty).

## Research-standard notes
* Observations are distinguished from inferences. M2b airline identities are inferred from routes; the AMDAR IDs are the data.
* M2 was descriptive and was run before the freeze. M1 was pre-registered; the hashes in `FREEZE.md` were verified before unblinding (`sha256sum -c` OK).
* The 01:33 event (E06) cannot be tested at Portland because its paths cross Australia. That was stated before unblinding.
