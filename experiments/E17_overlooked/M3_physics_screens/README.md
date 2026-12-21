# E17 M3: physics screens for channels whose data are not reachable here

`screens.py` → `screens.json`. Every number is an order-of-magnitude estimate.

| channel | expected signal | detection floor | verdict |
|---|---|---|---|
| **DART bottom pressure** (H088) | Impact KE 3.5e9 J (0.83 t TNT). Generated waves have the cavity scale (10–500 m). Bottom-pressure attenuation exp(−kh) at h = 4.5 km is 1e-25 for λ = 500 m and 3.5e-3 for λ = 5 km, where the energy is negligible. A naive energy-scaled long-wave bound, which ignores dispersion, gives ≤ 0.3 mm | ~1 mm; standard mode reports 15-min averages unless triggered at ~30 mm | **ruled out quantitatively**; also `www.ndbc.noaa.gov` is blocked |
| **GNSS TEC** (H092) | Acoustic energy into the atmosphere ≈ 1 % of KE = 3.5e7 J, i.e. 8e-6 × Beirut 2020, which gave ~0.1–0.3 TECU. Scaled: 2e-6 (linear) to 8e-4 TECU (sqrt) | ~0.02 TECU; and no receiver has ionospheric piercing points over the southern arc (nearest receivers 1,500–2,600 km) | **ruled out quantitatively**; GNSS archives blocked: `gnss.ga.gov.au`, `data.gnss.ga.gov.au`, `gage-data.earthscope.org`, `data.unavco.org`, `cddis.nasa.gov` |
| **Island infrasound/seismic/barometer, engine noise** (H069/H070) | Posterior closest approach to Cocos: median 415 km (CTT) to 457 km (LNAV); 1–2 % of paths within 100 km, at ~21:10–21:20. Christmas I. ≥ 1,170 km, Diego Garcia ≥ 2,070 km (`../proximity/island_proximity.json`) | Cruise jet noise couples to ground sensors only within ~10–30 km | **ruled out by distance**; IS06 Cocos waveforms are not served anyway (EarthScope HTTP 204) |
| **Lightning (aircraft-triggered)** (H207) | requires convective cloud on the route and a located stroke | — | **inaccessible**: no 2014 lightning data on any reachable host (`wwlln.net` blocked) |
| **Weather radars** (H027/H028) | 20–27 dB SNR hard-target echo for the 18:22–19:41 segment (catalog) | — | **inaccessible**: `www.bom.gov.au`, `thredds.nci.org.au` blocked; BMKG/TMD/IMD volume scans are not public |
| **SuperDARN / ionosondes** (H168/H169) | catalog rule-outs stand | — | `superdarn.ca` blocked |
| **WSPR** (H060) | claimed aircraft forward-scatter anomalies | — | **inaccessible** (`www.wsprnet.org`, `wspr.live`, `db1.wspr.live` blocked). Not independently testable here. A third-party pre-registered blind test exists (github lilani-dk/wspr-aircraft-blind-test, AUC 0.49–0.50). It is not adopted as evidence under the project rules, but it is the right design to replicate once spot data are reachable |
| **Seabird biologging** (H154/H199) | — | — | `www.movebank.org` blocked |
