"""mh370detect: reusable tools for empirical aircraft detectability in satellite imagery.

Modules
  fetch     anonymous S3 / HTTPS fetchers with an on-disk cache (NOAA JPSS buckets, ADS-B Exchange samples)
  geo       geodesy helpers (ECEF, great-circle destination, parallax line-of-sight to ellipsoid), land distance
  adsb      ADS-B Exchange snapshot/trace parsing and time interpolation
  viirs     VIIRS SDR readers (DNB, I5), per-pixel scan time, nearest-pixel lookup
  match     track-to-pixel matcher (iterative scan-time / apparent-position solution)
  detect    sensor-agnostic detectors: point source (D1), E12-census on 15" grid (D2), thermal point & contrail
            line statistic (D3), OLS degradation (D3-OLS), simple cloud flag
  controls  negative-control generators (random same-column points, time-shifted tracks)
  stats     Wilson intervals, stratified tables, null-result posterior factor

Detectors take plain 2-D numpy arrays plus pixel coordinates, so other pipelines (e.g. DMSP OLS, E16) can import
`mh370detect.detect` without the VIIRS-specific readers.
"""
__version__ = '0.1.0'
