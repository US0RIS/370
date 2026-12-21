# Ocean Infinity 2018: covered seabed traced from the weekly coverage maps

Compiled 2026-12-01. Data: `layers/oi-2018-coverage-traced.geojson` (5 features, WGS84 lon/lat). Script:
`src/trace-oi-2018-coverage.js` (`DEBUG=<dir>` also writes overlay PNGs of crosses, mask and box check). It replaces the
site boxes (`layers/oi-2018-sites.geojson`, `src/trace-oi-2018.js`) as the 2018 input of the "What's left" model; the
boxes stay in the repository and in the config (switched off) for comparison.

**These polygons are traced from small raster maps. They are not Ocean Infinity's survey outlines**, which have never been
published. Every feature has `method: traced` (or `derived`), its source map(s), dates and fit errors in its properties.

## Bottom line

- **Covered by 27 May 2018 (mapped): 104,100 km²** (union of the four sites), against **106,200 km²** reported in the
  same update (-2.0 %). The site boxes of Diagram 1 come to 108,077 km².
- **Per site the trace is within -5 % to +3 % of the reported figures** (table below), and Update #10's Site 1 map traces
  to 35,489 km² against "37,000 km² as of 1 April" (-4 %).
- **Georeferencing: RMS 0.06-0.37 km on the printed graticule crosses**, leave-one-out 0.1-0.6 km. Tracing adds about
  1 px (0.4-1.3 km, by map). A realistic edge accuracy is **1-2 km**.
- **What differs from the boxes:** (1) Site 1's coverage is 1,600 km² larger than its box: 2,980 km² of it lies *outside* the box (on the outer sides of
  both legs and at the south-west tips, plus ~1 km edge slivers from the two georeferences), while parts of the box edge
  fall just outside the shading (the updates' "grey shaded areas outside the indicative search area"); (2) the north end
  of Site 4, about **3,200 km²**, was not yet covered on 27 May and is kept as a separate `reported-unmapped` feature;
  (3) the Site 3 box traced from Diagram 1 is 1-5 km too wide (that trace took Site 3 by colour because its edges had gaps);
  the coverage map's own outline is narrower.
- **No gaps inside the shading are visible** in any final map. The maps are 0.4-1.3 km per pixel, so gaps narrower than a
  few km, and the data holes Ocean Infinity's 2024 slide shows, cannot be seen. That is why the model keeps an assumed
  detection probability below 1 (80 %, unchanged).

## Sources (primary)

All are Malaysia, Ministry of Transport, *MH370 Operational Search Update*, formerly at mh370.gov.my, archived on the
Internet Archive (`web.archive.org/web/<timestamp>id_/http://mh370.gov.my/en/mh370-underwater-search-2018?download=<n>:...`).
All 18 English updates (#1 30 Jan to #18 29 May 2018, `download=108` to `150`; #14 only in Mandarin, `141`) were
downloaded on 2026-12-01 and every map in them was inspected. From Update #6 on, each has, besides Diagram 1 (the site
boxes, used by `src/trace-oi-2018.js`), one small map per site with the surveyed area shaded light green (168, 206, 194)
and, from #9, coverage outside the boxes in a lighter tone. These are progress maps: in the March and early April updates
the shading stops part-way along the legs and leaves strips unsurveyed (for example Site 1 Area 3 east in #10).

Maps used:

| Map id | Update | Covered as of | Panel | Size (px) | km/px | SHA-256 of the PDF |
|---|---|---|---|---|---|---|
| site-1-u10 | #10, dated 3 Apr 2018 (`download=132`, archived 2021-04-11) | 1 Apr 2018 | Diagram 2, Site 1 | 586 x 612 | 0.93 | c5ec6e4c39215db3b9041095f0cab686806ab5a1787ee9a5c80b58cde7e7d7c8 |
| site-1-u18 | #18, dated 29 May 2018 (`download=150`, archived 2019-09-20) | 27 May 2018 | Diagram 2, Site 1 panel | 445 x 447 | 1.26 | 48421a60fad43a7bb5d5bc7cc3d3d03c454af9d151de7fcb69f013011b5f99ac |
| site-2-u18 | #18 | 27 May 2018 | Diagram 2, Site 2 panel (Areas 1-3 incl. Broken Ridge) | 610 x 442 | 0.39 | same |
| site-3-u18 | #18 | 27 May 2018 | Diagram 2, Site 3 panel | 538 x 564 | 0.74 | same |
| site-4-u18 | #18 | 27 May 2018 | Diagram 3 (Site 4) | 499 x 521 | 0.65 | same |

Site 1 was completed by 8 April (Update #11); its #18 panel is the smallest map, so the sharper #10 map is the base and the
#18 map adds what was covered after 1 April (973 km², mainly the Area 3 east strips).

Reported areas used as checks (text of the same updates): Site 1 "38,214 square kilometres includes additional areas ...
outside the indicative search area" (#11); Sites 1 + 2 "53,000" (#13-#16); Sites 1-3 "88,200" and Site 4 "18,000" as of
27 May (#18); "37,000 square kilometres" as of 1 April (#10). Ocean Infinity, 29 May 2018: "over 112,000 km²".

Weekly totals reported (km²), for reference: 4,500 (28 Jan), 7,500 (4, 12, 18 Feb), 8,200 (25 Feb), 16,000 (4 Mar),
24,000 (11 Mar), 29,500 (18 Mar), 33,000 (25 Mar), 37,000 (1 Apr), Site 1 38,214 + Site 2 7,500 (8 Apr), 53,000 + 11,500
(22 Apr), 53,000 + 23,500 (6 May), 53,000 + 33,000 (13 May), 88,200 + 8,000 (20 May), 88,200 + 18,000 (27 May).

**Secondary sources:** independent researchers (Victor Iannello at radiantphysics.com, Richard Godfrey, the Independent
Group) discussed the 2018 progress from these same weekly maps; I did not find a published digitised outline from them to
compare against (one web search, 2026-12-01), so nothing here is taken from them.

## Method

1. **Images.** The coverage maps are JPEGs embedded in the PDFs; the script takes the n-th `/DCTDecode` stream and checks
   its size. The PDFs are checked by SHA-256 and cached in `data/`.
2. **Graticule.** The maps carry small "+" crosses at every graticule intersection (Site 1: every 2°; Site 2: every 0.5°;
   Sites 3 and 4: every 1°). The tiny edge labels are unreadable, so the degree values were set from a first look and
   confirmed by where the site boxes fall. Each cross is found within ±7 px of a rough first guess by normalised
   correlation with a "+" template (sub-pixel by a parabola); crosses within 14 px of the frame are skipped (they are
   confused with the label ticks). The fit is **spherical transverse Mercator about the map's centre meridian, then an
   affine transform to pixels** (6 parameters), with iterative outlier rejection. The maps are conformal with meridians
   converging southward, UTM-like (in the Site 3 map the 97°E crosses drift 5 px right and the 100°E crosses 3 px left over
   two degrees of latitude); a plain lon/lat affine left 3-5 px residuals, TM + affine 0.1-0.4 px. Site 2's map is
   stretched horizontally (297 px per degree of longitude against 244 per degree of latitude); the affine absorbs that.
3. **Coverage mask.** Pixels of the shading colour (inside tone and the lighter outside tone; pale bathymetry is excluded
   because it is bluer), within 10 km of the site's box. Closed over crosses and labels (2 px) and over the outline lines
   between shaded areas, then grown into the outline where it touches the shading by 1 px of anti-aliasing plus half the
   measured line width: the shading stops at the inside of the black line and the line's centre is the edge. Where the
   shading meets bare bathymetry, the edge pixel is unmixed into a shading fraction, so the edge is sub-pixel. Specks under
   30 px are dropped; holes under 15 km² (crosses and the "AREA 3" label printed on the shading) are filled.
4. **Outline.** Marching squares (d3-contour) at the 0.5 level, Douglas-Peucker at 0.4 px, through the fit to lon/lat.
5. **Site 4 north end.** The Site 4 box (Diagram 1 trace) minus the Site 4 coverage, pieces wider than 5 km on average:
   one piece of 3,181 km² (`kind: reported-unmapped`, `method: derived`).

## Fit errors and checks

"Box check" draws the Diagram-1 box outline (a different map with its own graticule, `src/trace-oi-2018.js`, RMS 1.2 km)
into each coverage map and measures the distance from it to the black outline printed there; it is an independent check
of both georeferences together.

| Map | Crosses used | RMS | Max | Leave-one-out | Box check, median / 90 % | Line width |
|---|---|---|---|---|---|---|
| site-1-u10 | 8 of 8 | 0.33 km (0.35 px) | 0.62 km | 0.50 km | 1.40 / 2.33 km | 1.5 px |
| site-1-u18 | 8 of 8 | 0.37 km (0.30 px) | 0.54 km | 0.60 km | 1.26 / 2.53 km | 1.5 px |
| site-2-u18 | 9 of 9 | 0.06 km (0.16 px) | 0.10 km | 0.10 km | 0.59 / 1.58 km | 3.5 px |
| site-3-u18 | 12 of 12 | 0.23 km (0.31 px) | 0.30 km | 0.30 km | 1.85 / 4.44 km | 1.5 px |
| site-4-u18 | 4 of 4 | 0.07 km (0.10 px) | 0.11 km | n/a (3 left = exact fit) | 0.65 / 1.31 km | 2 px |

Site 4 has only 4 usable crosses (the other two sit under the box outline or are too faint); its fit is confirmed by the
box check (0.65 km median). Site 3's larger box-check figure is the Diagram-1 trace being too wide, not this fit.

## Areas

| Site | Traced covered, km² | Reported, km² | Traced / reported | Site box (Diagram 1), km² |
|---|---|---|---|---|
| Site 1 (Areas 1-3) | 36,490 | 38,214 (#11) | 0.95 | 34,903 |
| Site 2 (Areas 1-3, incl. Broken Ridge) | 14,933 | 14,786 (53,000 - 38,214) | 1.01 | 14,595 |
| Site 3 (Areas 1-2) | 34,386 | 35,200 (88,200 - 53,000) | 0.98 | 36,981 |
| Site 4, covered by 27 May | 18,454 | 18,000 (#18) | 1.03 | 21,598 |
| **All covered (union)** | **104,097** | **106,200** | **0.98** | **108,077** |
| Site 4 north end, not mapped | 3,181 | - | - | (part of the box) |

The per-site reported figures are rounded and their method is not stated; a shortfall of a few per cent is what a
half-pixel bias along the ~5,200 km of edges would give (Site 1 alone has ~2,700 km of edge at ~1 km/px), and the
light dotted fringe printed just outside some box edges (swaths running past the line) is too thin to trace.

Covered + north end = 107,300 km², still ~4,700 km² short of Ocean Infinity's "over 112,000 km²". AIS (layer
`oi-2018-ship`) puts Seabed Constructor north-east of the Site 4 box on 27-30 May and at 24.9-25.9°S on 30 May-7 June,
after the official end; no map of that work exists, so it is not in this layer.

## Effect on the "What's left" model

Config `sources/residual-config.json`, now "default v3": the 2018 search is `oi-2018-coverage-traced.geojson`, kind
`covered`, POD 0.8 (unchanged assumption). Two entries are kept with `"off": true`: the site boxes (the old input) and the
Site 4 north end (variant "+ north end"). `src/residual.js` now skips `off` entries and filters a layer by `kinds`.

| | Before (site boxes) | After (traced coverage, default) | Variant: + Site 4 north end |
|---|---|---|---|
| Prior removed by all searches | 68.9 % | 68.8 % | 69.6 % |
| ... by the 2018 search | 26.0 % | 25.8 % | 25.8 % + 0.9 % |
| Area holding 50 % of what is left | 10,378 km² (28 pieces) | 11,625 km² (17 pieces) | 10,927 km² |
| Area holding 80 % | 53,505 km² | 54,029 km² | 54,926 km² |
| Area holding 95 % | 138,212 km² | 138,311 km² | 139,493 km² |
| Share of the remaining probability that moved (total variation) | - | 3.6 % | 3.0 % |
| Remaining probability at 24-27°S | 14.2 % | 17.0 % | 14.6 % |
| Remaining probability at 35-37°S | 56.7 % | 54.0 % | 55.6 % |
| Remaining probability in the Site 4 north end | 0.75 % | 3.6 % | 0.78 % |
| Remaining probability in coverage outside the boxes | 3.5 % | 1.2 % | 1.2 % |
| 50 % area, largest pieces | 5,668 km² at 35.79°S 93.18°E; 3,259 km² at 26.07°S 101.27°E | 5,664 km² at 35.76°S 93.20°E; 4,518 km² at 26.22°S 101.18°E | 5,772 km² at 35.78°S 93.17°E; 3,605 km² at 26.07°S 101.30°E |

Where it moved: probability leaves the strips Ocean Infinity covered outside the Site 1 box near the CSIRO and Blelly &
Marchand points (35.5-36.5°S, 92.5-93.5°E, about -2.3 points together) and goes mainly to the unmapped north end of Site 4
(26.3-27°S, 100.5-101.2°E, +2.8 points), where the Nesterov drift band lies. The 50 % area's main piece near 35.8°S 93.2°E
is unchanged; its northern piece grows from 3,259 to 4,518 km² and now takes in the north end of Site 4. If that end is
counted as searched (the variant), the change is mostly the Site 1 effect and the 50 % area grows by 5 %. The Evidence
tab's "What the searches covered" factor (`src/evidence.js`) changes at 26.5-27°S (0.68 -> 1.0 at 26.5°S, 0.30 -> 0.78
at 26.75°S) and rises slightly at 29-31.5°S (Site 3's narrower true outline).

Not rerun: `src/suggestion.js` (the "our suggestion" layer runs all sensitivity cases and still measures overlap against
the site boxes), `src/sensitivity.js`.
