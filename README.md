# street-invest

Does permanently pedestrianizing a street change investment in the buildings
around it? This project studies Montreal, 2000-2017, with building permits as
the outcome. Seasonal (summer-only) pedestrian streets are not studied; they
only keep nearby addresses out of the control group.

The headline design is an address-level event study of renovation permits.
Treated addresses (within 50 m of a permanent pedestrianized segment) are
matched 3:1 to control addresses on a location score: a small convolutional
neural network's estimate, from pre-treatment maps, of how much the address's
street segment resembles a pedestrianized one.

## Layout

- `data/`: raw data (in Git LFS) and the scripts that build `data/processed/`.
  Variables are defined in `data/README.md`.
- `analysis/`: estimation scripts and `spec-ledger.md`, a log of every
  specification run.
  - `01_did_ring_permits.R`: segment-level staggered DiD, inner vs outer ring.
  - `04_matched_es_addresses.R`: headline matched address event study.
  - `05_descriptives.R`: descriptive tables and figures.
  - `06_location_score_cnn.R`: the CNN location score.
- `figures/`: figures for the paper and the scripts that make them.
- `tables/`: LaTeX tables.
- `text/`: project proposal (LaTeX).

## Run

From the repository root (the full data build, including the fetch scripts,
is in `data/README.md`):

```sh
git lfs pull
Rscript data/clean_montreal_street_panel.R
Rscript data/clean_address_panel.R
Rscript data/build_location_rasters.R
Rscript analysis/06_location_score_cnn.R        # location score (torch)
Rscript analysis/04_matched_es_addresses.R      # headline event study
Rscript analysis/04_matched_es_addresses.R residential
Rscript analysis/04_matched_es_addresses.R business
Rscript analysis/05_descriptives.R
Rscript analysis/01_did_ring_permits.R          # segment-level ring DiD
```
