# Montreal street segment panel

`clean_montreal_street_panel.R` creates a yearly street-segment panel from the
local geobase and pedestrianization source files.

## Run

From the repository root:

```sh
Rscript data/clean_montreal_street_panel.R
```

The script reads:

- `data/raw/geobase.json`
- `data/raw/projetpietonnisation2017.geojson`

The 2000–2017 panel and match report are written to `data/processed/`.

## Treatment definition

The treatment field includes `Permanent` and `Temporaire à permanent` projects.
The implementation year is the first four-digit year in
`ANNEE_IMPLANTATION_1`. A matched segment becomes treated in that year and
remains treated in later panel years.

Automatic matching requires the normalized project street name and both
normalized limit streets to match the geobase. Unmatched projects are listed
in `data/processed/pedestrianization_manual_review_template.csv`.

To add verified manual mappings, copy the template or create
`data/pedestrianization_manual_mappings.csv` with `ID_PROJET` and
`matched_segment_ids`. Multiple geobase segment IDs are separated with
semicolons. Rerun the cleaner after adding the file.
