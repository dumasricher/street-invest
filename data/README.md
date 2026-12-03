# Montreal street segment panel

`clean_montreal_street_panel.R` matches the City of Montreal pedestrian-street
catalog to geobase street segments and builds a yearly segment panel.

## Run

From the repository root:

```sh
Rscript data/clean_montreal_street_panel.R
Rscript data/clean_address_panel.R   # address-level permits; needs the outputs above
Rscript data/build_location_rasters.R   # CNN raster maps; needs both outputs above
```

Requires R packages `sf`, `lwgeom`, `dplyr` (>= 1.1), `tidyr`, `stringi`, `terra` (for `build_location_rasters.R`)
(and `cancensus`, `jsonlite`, `curl` for `fetch_matching_covariates.R`;
`jsonlite`, `curl` for `fetch_map_layers.R`).
The run takes about 10 minutes, most of it matching building permits;
`clean_address_panel.R` takes about 6 more. Both source `address_helpers.R`
(street-name keys).

Inputs:

- `data/raw/geobase.json`: geobase street centreline segments (`ID_TRC`)
- `data/raw/projetpietonnisation2017.geojson`: pedestrian-street catalog, one
  point per project, last updated June 2017
- `data/raw/permis-construction.csv`: building permits issued by the boroughs
  ([permis-construction](https://donnees.montreal.ca/dataset/permis-construction)),
  one row per permit, 1990 onward. The committed copy was downloaded on
  2026-11-22 (564,350 permits). The City updates the file weekly. To refresh
  it, delete the file and rerun the script, which downloads it when missing,
  then update `SHA256SUMS.txt`.

- `data/raw/metro_stations_osm.geojson`: metro stations from OpenStreetMap
  (Overpass API), downloaded 2026-11-25
- `data/raw/census2006_da_montreal.gpkg`: 2006 Census dissemination areas for
  the island of Montreal (census division 2466), from CensusMapper via the
  `cancensus` R package

The last two are written by `data/fetch_matching_covariates.R` (needs a
CensusMapper API key in `CM_API_KEY`). Rerun it only to refresh them, then
update `SHA256SUMS.txt`. The STM's own shapefile
([stm-traces-des-lignes-de-bus-et-de-metro](https://donnees.montreal.ca/dataset/stm-traces-des-lignes-de-bus-et-de-metro))
was unavailable when these were fetched, so the stations come from OpenStreetMap.

- `data/raw/address_points.csv`: the City's address points
  ([adresses-ponctuelles](https://donnees.montreal.ca/dataset/adresses-ponctuelles),
  snapshot of 2020-12-17), cut to the 283,361 points in the City of Montreal
  (of 345,978 in the agglomeration) and to the id, street name parts, civic
  range and MTM-8 coordinates. Written by `data/fetch_address_points.R`;
  rerun it only to refresh the file, then update `SHA256SUMS.txt`.

- `data/raw/admin_boundaries.geojson`: borough and linked-city outlines
  ([limites-administratives-agglomeration](https://donnees.montreal.ca/dataset/limites-administratives-agglomeration)),
  downloaded 2026-11-29
- `data/raw/metro_lines_osm.geojson`: metro tracks from OpenStreetMap
  (Overpass API, `railway=subway` ways without a `service` tag), downloaded
  2026-11-29

These two are map context only (figures in `figures/`), written by
`data/fetch_map_layers.R`. Rerun it only to refresh them, then update
`SHA256SUMS.txt`.

Raw data files are stored with Git LFS (see `.gitattributes`). After cloning,
run `git lfs install` and `git lfs pull` to fetch them.

## Outputs (`data/processed/`)

| File | Content |
|---|---|
| `montreal_street_segments.gpkg` | One row per geobase segment with geometry (EPSG:32188), treatment year, distance to the nearest ever-treated segment, centroid lon/lat, matching covariates (see below) |
| `montreal_street_segment_panel.csv` | Segment x year panel, 2000-2017, no geometry. Join to the GeoPackage on `ID_TRC` |
| `pedestrianization_segment_crosswalk.csv` | Project-to-segment matches, with the match method |
| `pedestrianization_project_matches.csv` | One row per project: matched length vs catalog length, method, review flag |
| `pedestrianization_manual_review.csv` | Treated projects flagged for manual checking |
| `permit_segment_matches.csv` | One row per permit (all years): matched `ID_TRC`, match method, distance from the permit point to the segment |
| `permit_borough_coverage.csv` | First year each borough is covered by the permit file |
| `address_points.gpkg` | One row per address point (EPSG:32188): civic address, street segment `ID_TRC` (see below) and its borough, `segment_method`, `permit_start_year`, distance to the nearest permanent and seasonal pedestrianized segment, permit history 2000-2017, pre-2004 `building_use` |
| `address_permit_counts.csv` | Address x year permit counts by type, with the address's `ID_TRC`, 2000-2017, only address-years with at least one permit; other years from `permit_start_year` on are 0 |
| `permit_address_matches.csv` | One row per permit (all years): matched `ID_ADRESSE`, match method, number of candidates, distance from the permit point |
| `location_raster.tif` | Pre-treatment raster maps of the island at 25 m cells for the location-score CNN (see below) |
| `segment_midpoints.csv` | One row per segment: midpoint, raster row and column, borough, 1 km grid cell, treatment flags and distances |
| `building_uses_2000_2003.csv` | One row per building with a use from 2000-2003 permits (the use bands, see below): `building` key, `by_address`, `x`, `y` (EPSG:32188), `use`, `n_permits`, `first_year`, `last_year` |
| `address_use_counts_50m.csv` | One row per address point: `ID_ADRESSE` and the number of buildings of each use (those of `building_uses_2000_2003.csv`) within 50 m, `use_commercial_50m`, `use_mixed_50m`, `use_industrial_50m`, `use_institutional_50m`, `use_residential_50m`. Balance-only covariates of `analysis/04_matched_es_addresses.R` (cnn mode) |

## Matching method

Each project (all 53, including seasonal ones) is matched to segments of the
named street within 1 km of the project point. Street names are normalized
(accents, street type, particles, direction, ordinals removed), with a
one-character fuzzy fallback for names of six or more characters.

1. `limits`: both limit streets are found. Keep named-street segments whose
   midpoint lies between the two limit crossings, within 40 m of the line
   joining them.
2. `one_limit`: one limit is found. The other end is set by reflecting that
   limit through the project point. The catalog point sits at the middle of
   the project (`point_position` is about 0.5 for `limits` matches).
3. `radius`: no usable limits. Keep named-street segments that lie mostly
   within half the project length of the point.
4. `+trimmed`: a between-limits match longer than twice the catalog length is
   cut back to segments near the point. `+nearest`: nothing qualified, so the
   nearest named segment is used.

A project is flagged `needs_review` when it is unmatched, did not use both
limits, or its matched length is below half the catalog length (or above twice
it for multi-segment matches). A single segment that is longer than a short
project is expected and not flagged.

## Treatment definition

- Treated projects: `Permanent` and `Temporaire à permanent`.
- `treatment_year`: first year in `ANNEE_IMPLANTATION_1` (first exposure,
  including temporary pilots). `permanent_year`: `ANNEE_IMPLANTATION_2` for
  temporary-to-permanent projects, otherwise the first year.
- Segments matched to several projects take the earliest year.
- `treated` is `NA` for ever-treated segments whose catalog year is missing
  (`treatment_year_missing == 1`). Exclude them from the control group.
- Seasonal projects (`Temporaire`, `Temporaire saisonnière`) are tracked
  separately from `treated`. `seasonal_segment == 1` marks segments ever
  matched to one; `seasonal_year` is the first year of closure (catalog years
  such as `2006…` mean recurring every summer since then). In the panel,
  `seasonal` is 1 from `seasonal_year` onward (`NA` when the year is unknown,
  `seasonal_year_missing == 1`), and `seasonal_event_time = year -
  seasonal_year`. `dist_to_seasonal_m` is the distance to the nearest seasonal
  segment. Seasonal segments are not treated, but are poor controls.

## Building permits

Panel variables, counted by year of issue (`date_emission`) and by
`code_type_base_demande`:

| Variable | Permit type |
|---|---|
| `permits_construction` | `CO`: new construction |
| `permits_transformation` | `TR`: transformation / renovation |
| `permits_demolition` | `DE`: demolition |
| `permits_certificate` | `CA`: certificate of authorization (trees, signs, pools, fences, ...) |
| `permits_total` | all of the above |
| `permits_observed` | 1 when the segment-year is covered by the permit file |

Counts are `NA` when `permits_observed == 0`. Segments outside the City of
Montreal (Westmount, Mont-Royal, ... : geobase borough `N/A`) have no permits.
Some boroughs enter the file late. A borough is covered from the first year its
count reaches half its median yearly count (see
`permit_borough_coverage.csv`): Pierrefonds-Roxboro and Saint-Léonard from
2002, Montréal-Nord from 2004, Outremont from 2016. A segment on a borough
boundary is observed only when both of its City sides are covered.

Matching. Each permit address (`emplacement`, e.g. `4573 A rue Clark`) is
parsed into civic number, street name, street type and direction. Geobase
segments carry a civic range per side (`DEB_GCH`-`FIN_GCH`, `DEB_DRT`-`FIN_DRT`).

1. `address`: same street name key (as for the pedestrian catalog), same
   borough, number inside a side's range. Ties are broken by direction
   (Est/Ouest), number parity, street type, then distance to the permit point.
2. `named_near`: no range contains the number. Nearest same-name segment
   within 150 m of the permit point.
3. `nearest`: nearest segment of any name within 100 m.
4. `address_gap`: no coordinates. Same-street range closest to the number,
   within 100 numbers.

Civic number `99999` is treated as unknown. Of the 283,608 permits issued in
2000-2017, 99.8% are matched, 99.4% by address. Address matches lie a median
23 m from the permit point. The 0.6% beyond 300 m are mostly large lots
(malls, institutions, industrial sites), where the point is the lot centroid.

The map of permanent projects, `figures/fig_map_projects.pdf`, is drawn by
`figures/map_projects.R` from the segments GeoPackage.

## Matching covariates

Fixed segment attributes in `montreal_street_segments.gpkg`, for building a
matched control group. All describe the area before the first treatment
cohort (2004), except road class.

| Variable | Definition |
|---|---|
| `road_class` | Geobase `CLASSE` as a label: local (0), pedestrian way (1), business place (2), quay (3), private (4), collector (5), secondary artery (6), principal artery (7), highway (8), planned (9) |
| `road_rank` | Road hierarchy, a proxy for street width: 1 local, 2 collector, 3 secondary artery, 4 principal artery, 5 highway; `NA` for classes 1-4 and 9 |
| `dist_metro_m` | Distance from the segment to the nearest metro station (m). The 65 island stations, all open since 1988; Laval (2007) and REM stations excluded |
| `intersections_per_km2` | Junctions (geobase nodes where 3 or more segments meet) per km² within 500 m of the segment centroid |
| `pop_density_2006` | Persons per km², 2006 |
| `median_hh_income_2006` | Median household income ($, 2005 income), household-weighted mean of DA medians |
| `renter_share_2006` | Share of occupied private dwellings that are rented |
| `carfree_commute_share_2006` | Share of commuters going to work by public transit, on foot or by bicycle |

The census variables average the dissemination areas (DA) that overlap a 500 m
circle around the segment centroid, weighting each DA by the share of its area
inside the circle (density is assumed uniform within a DA). A DA with a
suppressed value (32 of 3,175, plus 35 whose suppressed income is coded 0) is
left out of that variable. Income, tenure and commute mode come from the 20%
long-form sample. The census variables are `NA` for 256 segments, mostly on
Île Sainte-Hélène, Île Notre-Dame and Cité du Havre, where no resident
population is reported.

Caveats: road class is the current (2026) geobase class, so it is measured after
treatment; a pedestrianized street can since have been reclassified (e.g. to
class 1). The geobase has no street-width field.

## Address-level permits

`clean_address_panel.R` matches each permit to the address point of the same
street (normalized with the segment matching's key), direction and number
parity whose civic range contains the permit's number. When several points
qualify (the same street name in two boroughs, overlapping ranges), the one
nearest the permit point is kept (or, without coordinates, nearest the
permit's matched segment), and it must lie within 300 m. There is no spatial
fallback, so a permit is never given to a neighbouring address.

Of the 283,608 permits issued 2000-2017, 97.4% match an address (demolitions
82.8%, since a demolished building's number is often gone from the 2020
snapshot). Matched addresses lie a median 6 m from the permit point (95th
percentile 56 m).

Each address is assigned the nearest geobase segment of its own street (same
street key), so a corner address is not given the cross street; 99.7% of
addresses get one within 100 m. The other 940 get the nearest segment of any
street (`segment_method`). Segments carry a median of 6 addresses.

An address-year is observed from the `permit_start_year` of its segment (see
above). Caveats: address points are a 2020 snapshot, so
addresses created after 2000 (new buildings, renumbering) are included and
addresses that disappeared before 2020 are missing. `first_construction_year`
flags addresses whose permits include new construction.
`building_use` classifies an address from the building type
(`description_type_batiment`) of its permits issued before 2004, the first
treatment cohort, so it does not depend on post-treatment permits:
`residential` (Résidentiel, Habitation), `business` (commercial, retail,
service, industrial), `mixed` (mixed-use building types, or both residential
and business permits), `other` (public, institutional, ...), and `NA` for
addresses with no permit before 2004 (about three quarters of them). A point can carry a
civic range covering several buildings or a large institution (one address has
483 permits).

## Location-score rasters

`build_location_rasters.R` (run after the two cleaners, about four minutes)
writes the inputs of the location-score CNN
(`analysis/06_location_score_cnn.R`). `location_raster.tif` is a float32
GeoTIFF in EPSG:32188 at 25 m cells, covering the street network plus a 1 km
margin, with one band per layer:

| Band | Content |
|---|---|
| `road_local`, `road_collector`, `road_artery` | Metres of centreline of that road group in the cell. Pedestrian ways and the other minor classes count as local (the build stops if a pedestrianized segment would enter as a pedestrian way), so a street reclassified after pedestrianization is not given away |
| `addresses` | Address points (2020 snapshot) in the cell |
| `permits_construction`, `_transformation`, `_demolition`, `_certificate` | Permits issued 2000-2003, by type, at the permit's coordinates (or its matched segment's midpoint when it has none) |
| `dist_metro` | Distance from the cell centre to the nearest of the 65 island metro stations (m) |
| `pop_density`, `median_income`, `renter_share`, `carfree_share` | 2006 Census values of the DA covering the cell centre (`NA` outside any DA or where suppressed) |
| `use_commercial`, `use_mixed`, `use_industrial`, `use_institutional`, `use_residential` | Use bands: buildings in the cell by their use from permits issued 2000-2003 (see below) |

The five use bands count buildings, not permits. A building is the matched
address of a permit (placed at the address point), or, for a permit without an
address match, the permit's coordinates (or its matched segment's midpoint).
Permits without an address match at the same point are one building, so
permits with neither an address match nor coordinates are placed at their
segment's midpoint and those of one segment collapse to a single building
there.
Each permit gets a use from its building type and category, case- and
accent-insensitive: mixed (type contains "mixte" or "commercial - habitation",
or category "Mixte"), commercial (commercial, commerce, commerce de détail,
service, or category "Édifice à bureau"), industrial (industriel, industrie),
institutional (gouvernemental, public, institutionnel, communautaire,
équipements collectifs, services publics) and residential (résidentiel,
habitation). Types "Non", "Usage Multiple", blank (and the one "agricole") get
no use. A permit whose type matches several uses takes the first in the
order mixed > commercial > industrial > institutional > residential, except
that "Services publics" is institutional, not commercial. A building likewise
takes the first use, in the same order, over its 2000-2003 permits and adds 1
to that band only. The window is 2000-2003, not all years before 2004, because
borough permit records start in different years. The build checks that the
band totals equal the number of buildings, that every contributing permit's
issue date (as read) lies in 2000-2003, and, when a `location_raster.tif`
from an earlier build exists, that the first 13 bands are identical to its
(skipped on a fresh checkout). The buildings are written to
`building_uses_2000_2003.csv`, and the number of them of each use within 50 m
of every address point to `address_use_counts_50m.csv`; the classifier is in
`address_helpers.R`. This is not the address-level `building_use` above
(building use), which has its own labels and window.

The use bands are part of the raster, but the live location score does not
use them: `analysis/06_location_score_cnn.R` trains on the 13 other bands by
default, since the score trained on all 18 failed the pre-registered rule
(`analysis/spec-ledger.md`, 2026-12-03); its `use_bands` argument trains on
all 18.

All bands describe the city before the first treatment cohort (2004), except
the address snapshot, the current road class (relabelled as above) and the
2006 census, as for the matching covariates. `segment_midpoints.csv` gives each
segment's midpoint (half its length along the line) and the raster cell that
holds it, so a 40 x 40 window (1 km) around it lies inside the raster.

## Manual mappings

Create `data/pedestrianization_manual_mappings.csv` with columns `ID_PROJET`
and `matched_segment_ids` (geobase `ID_TRC`, separated by `;`). A mapping
replaces the automatic match for that project. Rerun the cleaner after editing.
