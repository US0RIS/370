# E04b — Pre-registered 8-station T-phase stack (IRIS/EarthScope data)

Extends E04 with stations made reachable via `service.earthscope.org`: AU.XMIS (Christmas I.), G.RODM
(Rodrigues), G.RER (Réunion), S1.AUBUS (Busselton), S1.AUALB (Albany), AU.GIRL (WA), plus II.COCO and G.AIS.
Full-day records for 8 March (`data/cache/seismic/`, not committed; re-fetch with the FDSN URL pattern in
`run.py`/README). The pre-registration is in `FREEZE.md`, written before the run.

**Primary result:** statistic 7.75 at 20.0°S (search-box edge), origin 00:29:10; **p = 0.19** (n = 300
empirical time shifts; 99 % null = 9.31). **Null.**
Leave-one-out stacks (exploratory): p = 0.09–0.36. None is significant; best latitudes scatter between the
box edge (20°S) and 38°S. That is the signature of background noise, not a coherent source.

**Status: negative result (pre-registered).** Together with E04, island and WA-coast seismometers show no
detectable impact T-phase from any 20–40°S point on the 7th arc between 00:19:30 and 00:35 UTC. Caveats:
detection sensitivity is limited (E04 injections: 5–8× STA/LTA boosts needed). Some paths are blocked by
bathymetry (Ninetyeast Ridge, Broken Ridge; Mascarene paths to RER/RODM). There is no absolute source-level
calibration. No catalogued positive-control T-phase was reachable (USGS/ISC event services are not allowed
here; the EarthScope event service is retired).
