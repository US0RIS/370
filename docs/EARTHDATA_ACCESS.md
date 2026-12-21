# Getting NASA Earthdata access for the original VIIRS imagery

**Goal:** download the original Suomi-NPP VIIRS Day/Night Band (DNB) Level-1B radiances and geolocation for
the 18:55:37 UTC 7 March 2014 pass from NASA LAADS DAAC. That lets this project examine the candidate light
directly instead of relying on second-hand descriptions.

Everything below is done by you. Never paste the token into chat. It goes only into the cloud environment's
settings, where the network proxy adds it to requests for you. Claude never sees it.

## 1. Create an Earthdata Login account (free, about 5 minutes)
1. Open https://urs.earthdata.nasa.gov/users/new and register. Any affiliation is accepted; "Research" is fine.
2. Confirm the e-mail link.

## 2. Authorise LAADS for the account
1. Sign in at https://ladsweb.modaps.eosdis.nasa.gov/ (Login, top right, then "Earthdata Login").
2. Approve the "LAADS DAAC" / "LAADS Web" application when asked.
   You can check it later at https://urs.earthdata.nasa.gov/profile → *Applications → Authorized Apps*.

## 3. Generate a user token
1. At https://urs.earthdata.nasa.gov/ open your profile and choose **Generate Token**.
   (LAADS also offers this under Login → *Generate Token* on ladsweb.)
2. Copy the token. It is valid for 60 days.

## 4. Store it as a network secret on this project's cloud environment
1. In the Claude app, open the cloud environment menu in this session's title bar. The environment is
   **"us0ris-370 (MH370 research)"**. Choose **Edit**.
2. Under **Network secrets** (called *API credentials* in older app versions), add:
   - Host: `ladsweb.modaps.eosdis.nasa.gov`
   - Header: `Authorization`
   - Prefix: `Bearer`
   - Value: the token
3. Save, then start a new session on this environment (or tell me here; a running session usually picks it up
   within a minute).

## 5. What will be downloaded (about 1 GB in total)
The collection is 5200 (VIIRS Collection 2), product `VNP02DNB` (calibrated DNB radiance) plus `VNP03DNB`
(geolocation, including view zenith and azimuth):

| Purpose | Day of year 2014 | Granule start (UTC) |
|---|---|---|
| Candidate pass, 7 Mar | 066 | 1848, **1854**, 1900 |
| Next-night pass (light absent?) | 067 | passes over 4–7°N, 93–95°E |
| 9M-MRO as MH195, 2 Mar | 061 | Bay of Bengal pass (from the ADS-B time) |
| 9M-MRO as MH370, 6 Mar | 065 | South China Sea pass |
| Earlier nights (boats, fixed lights) | 060–065 | same area |

Example request, which runs once the secret is in place:
```
curl -sSfL -o VNP02DNB.A2014066.1854.nc \
  "https://ladsweb.modaps.eosdis.nasa.gov/archive/allData/5200/VNP02DNB/2014/066/<exact file name from the listing>"
```

## 6. What will be done with it (pre-registered in `experiments/E12_viirs_dnb_direct/PLAN.md`)
- Locate the pixel; measure its radiance and the local noise from the raw L1B rather than a mapped product;
  check the quality flags.
- Measure the brightness of the 8 identified airliners and of 9M-MRO on 2 and 6 March under the same viewing
  geometry, to get a detection-probability model.
- Run a blind false-positive census: how many equal-or-brighter isolated pixels appear per 10⁴ km² of open sea
  in the same scan, the same granule and other nights. This gives the chance that a pixel this bright lands
  within the kinematically allowed region by chance.
- Check for striping, detector or crosstalk artefacts, and South Atlantic Anomaly–type particle hits
  (single-pixel, single-detector events).
- Check for along-scan duplication (VIIRS bow-tie deletion and aggregation zones).

## Other credentials that would help (optional)
| Service | Why | Host for the network secret |
|---|---|---|
| NASA Earthdata (the same token) | TRMM/GPM radar, CALIPSO, MODIS from GES DISC / ASDC | `gpm1.gesdisc.eosdis.nasa.gov`, `asdc.larc.nasa.gov` (these hosts also need adding to the environment's allowed hosts) |
| Space-Track.org | Archival TLEs for 2014 coverage calculations | `www.space-track.org` (login uses username/password, so the secret type is *basic*) |
| EUMETSAT Data Store | Meteosat-7 IODC (57.5°E) 2014 imagery over the Indian Ocean | `api.eumetsat.int` |
