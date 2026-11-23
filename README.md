# street-invest

Does pedestrianizing a street change local investment? This project studies
Montreal, comparing building permits on street segments near pedestrianized
streets with permits on segments farther away, over 2000-2017.

## Layout

- `data/`: raw data (in Git LFS) and `clean_montreal_street_panel.R`, which
  builds the segment-by-year panel in `data/processed/`. Variables are
  defined in `data/README.md`.
- `analysis/`: estimation scripts, such as the staggered difference-in-differences
  in `01_did_ring_permits.R`, and `spec-ledger.md`, a log of every specification run.
- `figures/`: figures for the paper and the scripts that make them.
- `text/`: project proposal (LaTeX).

## Run

From the repository root:

```sh
git lfs pull
Rscript data/clean_montreal_street_panel.R
Rscript analysis/01_did_ring_permits.R            # permanent pedestrianization
Rscript analysis/01_did_ring_permits.R seasonal   # seasonal pedestrianization
```
