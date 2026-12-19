# street-invest: replication package

Replication package for *The Effect of Street Pedestrianization on Local
Investment: Evidence from Montreal* (Alexandre Dumas-Richer, University of
British Columbia). The paper is `text/paper.pdf`.

Does permanently pedestrianizing a street change investment in the buildings
around it? The paper studies Montreal, 2000-2017, with building permits as the
outcome. Addresses within 50 m of a permanent pedestrianized segment are matched
3:1 to control addresses on a location score: a small convolutional neural
network's estimate, from pre-treatment maps, of how much the address's street
segment resembles a pedestrianized one. The paper then estimates a staggered
event study of renovation permits on the matched sample.

## Contents

- `data/raw/`: raw data, stored with Git LFS, with checksums in
  `SHA256SUMS.txt`. Sources and download dates are in `data/README.md`.
- `data/`: scripts that build `data/processed/` from the raw data, plus the
  `fetch_*.R` scripts that downloaded some raw files (needed only to refresh
  them). Every variable is defined in `data/README.md`.
- `analysis/`
  - `06_location_score_cnn.R`: the CNN location score.
  - `04_matched_es_addresses.R`: matching and the event study (all addresses,
    and the residential and business subsamples).
  - `05_descriptives.R`: descriptive tables and figures.
- `figures/`: the paper's figures, the two map scripts, and `fig_style.R`
  (shared plot style).
- `tables/`: the paper's LaTeX tables.
- `text/`: `paper.tex`, its bibliography `refs.bib`, and the compiled
  `paper.pdf`.

## Requirements

- R (4.x) with `sf`, `lwgeom`, `terra`, `data.table`, `dplyr` (>= 1.1),
  `tidyr`, `stringi`, `ggplot2`, `patchwork`, `viridisLite`, `MASS`,
  `MatchIt`, `fixest`, `torch` and `kableExtra`. The fetch scripts also need `jsonlite`, `curl` and
  `cancensus` (with a CensusMapper API key).
- Ghostscript (`gs`), used by `figures/fig_style.R` to write the PDFs.
- A LaTeX distribution with `latexmk`, `biblatex` and `bibtex`.
- Git LFS.

## Reproducing the paper

From the repository root:

```sh
git lfs install && git lfs pull

# 1. Build the data (about 20 minutes)
Rscript data/clean_montreal_street_panel.R
Rscript data/clean_address_panel.R
Rscript data/build_location_rasters.R

# 2. Location score and event study
Rscript analysis/06_location_score_cnn.R
Rscript analysis/04_matched_es_addresses.R
Rscript analysis/04_matched_es_addresses.R residential
Rscript analysis/04_matched_es_addresses.R business

# 3. Descriptive exhibits and maps
Rscript analysis/05_descriptives.R
Rscript figures/map_projects.R
Rscript figures/map_matched_zones.R

# 4. The paper
cd text && latexmk -pdf paper.tex
```

Intermediate files go to `data/processed/` and `analysis/output/` (both
git-ignored); tables and figures overwrite those in `tables/` and `figures/`.

| Exhibit | Produced by |
|---|---|
| Fig. project map | `figures/map_projects.R` |
| Fig. matched-zones map | `figures/map_matched_zones.R` |
| Fig. location score density | `analysis/04_matched_es_addresses.R` |
| Figs. event studies (all, business, residential) | `analysis/04_matched_es_addresses.R` |
| Fig. renovation index, Fig. citywide permits | `analysis/05_descriptives.R` |
| All tables | `analysis/05_descriptives.R` |
