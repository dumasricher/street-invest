# Montreal street segment panel

`clean_montreal_street_panel.R` matches the City of Montreal pedestrian-street
catalog to geobase street segments and builds a yearly segment panel.

## Run

From the repository root:

```sh
Rscript data/clean_montreal_street_panel.R
```

Requires R packages `sf`, `lwgeom`, `dplyr` (>= 1.1), `tidyr`, `stringi`.
The run takes about 10 minutes, most of it matching building permits.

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

Raw data files are stored with Git LFS (see `.gitattributes`). After cloning,
run `git lfs install` and `git lfs pull` to fetch them.

## Outputs (`data/processed/`)

| File | Content |
|---|---|
| `montreal_street_segments.gpkg` | One row per geobase segment with geometry (EPSG:32188), treatment year, distance to the nearest ever-treated segment, centroid lon/lat |
| `montreal_street_segment_panel.csv` | Segment x year panel, 2000-2017, no geometry. Join to the GeoPackage on `ID_TRC` |
| `pedestrianization_segment_crosswalk.csv` | Project-to-segment matches, with the match method |
| `pedestrianization_project_matches.csv` | One row per project: matched length vs catalog length, method, review flag |
| `pedestrianization_manual_review.csv` | Treated projects flagged for manual checking |
| `permit_segment_matches.csv` | One row per permit (all years): matched `ID_TRC`, match method, distance from the permit point to the segment |
| `permit_borough_coverage.csv` | First year each borough is covered by the permit file |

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

The map `figures/map_treated_segments.pdf` is drawn by
`figures/map_treated_segments.R` from the segments GeoPackage.

## Manual mappings

Create `data/pedestrianization_manual_mappings.csv` with columns `ID_PROJET`
and `matched_segment_ids` (geobase `ID_TRC`, separated by `;`). A mapping
replaces the automatic match for that project. Rerun the cleaner after editing.
