# Pedestrianization Project Map

## Intent

Create a reproducible Python script that maps every pedestrianization project in
`data/raw/projetpietonnisation2017.geojson` and color-codes projects by the
`ANNEE_IMPLANTATION_1` value. The output is a static PNG in `figures/`.

## Goals

- Read the supplied GeoJSON with GeoPandas.
- Preserve year strings exactly as represented in the source, including ranges
  and ellipses.
- Show missing implementation years as `Unknown`.
- Add geographic context with an Esri World Street Map basemap.
- Save a publication-readable figure with a legend and title.

## Non-goals

- Geocoding or correcting source records.
- Converting year ranges into a continuous numeric timeline.
- Adding a new boundary or street dataset to the repository.

## Constraints

- The script belongs in the existing `scipts/` directory.
- The figure belongs in the existing `figures/` directory.
- The source data is in WGS84; the basemap requires Web Mercator.
- Basemap tiles are fetched at runtime through `contextily`, so the script
  requires network access when executed.

## Approaches

1. **Focused categorical map:** self-contained GeoPandas/Matplotlib map without
   external context. Simple and portable, but less useful for orientation.
2. **Context basemap (selected):** reproject points to EPSG:3857 and overlay an
   Esri World Street Map tile layer with `contextily`. This best satisfies the
   requested Montreal location plot, at the cost of a runtime basemap
   dependency and network access.
3. **Continuous timeline:** parse ranges and use a sequential scale. Compact,
   but changes the source categories and obscures the original labels.

## Design

`scipts/plot_pedestrianization_projects.py` will resolve paths relative to the
repository root, load the GeoJSON, normalize only null/blank year values to
`Unknown`, reproject to EPSG:3857, and plot all records with a discrete
palette. It will add a contextily basemap, a legend titled
`Implementation year`, a scale-friendly title, and export
`figures/pedestrianization_projects_by_year.png` at 300 DPI.

The builder may choose a sensible categorical palette and figure dimensions,
provided that adjacent year categories remain distinguishable and the output
directory is created if needed. Esri World Street Map is used as the context
layer because it provides geographic orientation without requiring a private
API key.
