---
name: data-analysis
description: R analysis pipeline for the Montreal pedestrianization project, covering exploration, difference-in-differences and event-study regressions on the street-segment panel, and LaTeX-ready tables and figures. Use when the user asks to analyze the panel, run a regression or event study, get summary stats, compare treated and control segments, study permit outcomes or spillovers, or points at a file in `data/processed/` and asks for empirical results. Writes numbered R scripts to `analysis/`, figures to `figures/` and tables to `tables/`.
argument-hint: "[analysis goal, e.g. 'event study of permits_total on pedestrianization']"
allowed-tools: ["Read", "Grep", "Glob", "Write", "Edit", "Bash", "Monitor"]
---

# Data Analysis Workflow (street-invest)

Run an analysis in R on the Montreal street-segment panel: load, explore,
estimate, and produce output that `text/` can include in LaTeX.

**Input:** `$ARGUMENTS`, an analysis goal (e.g. "event study of
`permits_construction`, clustered by segment") or a file in `data/processed/`.

Adapted from the `data-analysis` skill in
[pedrohcgs/claude-code-my-workflow](https://github.com/pedrohcgs/claude-code-my-workflow)
(MIT, see `LICENSE` in this folder).

---

## Project layout

| Path | Role |
|---|---|
| `data/clean_montreal_street_panel.R` | Builds everything in `data/processed/`. The only place data is cleaned or matched |
| `data/processed/montreal_street_segment_panel.csv` | Segment x year panel, 2000-2017 (865,116 rows, 48,062 segments) |
| `data/processed/montreal_street_segments.gpkg` | Segment geometry and attributes (EPSG:32188), join on `ID_TRC` |
| `data/processed/permit_segment_matches.csv` | One row per permit (1990-2026) with its segment, permit type and match method |
| `data/README.md` | Variable definitions and matching rules. **Read it before Phase 0** |
| `analysis/` | Analysis scripts, numbered: `01_descriptives.R`, `02_event_study.R`, ... |
| `analysis/output/` | `saveRDS()` objects and run logs (gitignored, regenerated) |
| `figures/` | Figures for the paper (PDF) |
| `tables/` | Regression and summary tables (`.tex`) for `\input{}` in `text/` |
| `analysis/spec-ledger.md` | Log of every specification estimated |

`data/processed/` is gitignored. If it is missing, run
`Rscript data/clean_montreal_street_panel.R` (about 10 minutes). The raw data
are in Git LFS, so if the script says a file is an LFS pointer, run `git lfs pull`.

---

## Constraints

- **Never clean data in `analysis/`.** If an analysis needs a new variable
  built from raw data (a new permit grouping, a new distance), add it to
  `data/clean_montreal_street_panel.R` and document it in `data/README.md`.
  Simple transformations of panel columns (logs, bins, sample flags) belong in
  the analysis script.
- **Match the existing R style.** Use `suppressPackageStartupMessages({ library(...) })`
  at the top, never `require()`. Use the native pipe `|>`, paths relative to the
  repository root, and a `# ---- Section ----` header for each section. Put
  settings (years, distance bands, sample rules) in variables at the top, not
  hardcoded inline.
- **Packages.** Installed: `fixest`, `ggplot2`, `dplyr`, `tidyr`, `sf`,
  `data.table`, `kableExtra`, `patchwork`. `modelsummary` and `did` are **not**
  installed. Use `fixest::etable()` for `.tex` tables. Ask before installing a
  package.
- **Seed** only if the script uses randomness (bootstrap, permutation,
  matching with random tie-breaks): `set.seed()` once at the top, in YYYYMMDD
  form.
- **Save** key objects (models, summary tables, estimation samples) with
  `saveRDS()` to `analysis/output/`.

---

## Data facts that shape every specification

Check these in Phase 0. The numbers come from the current build; recompute
them if the cleaner has changed.

- **Treatment** is `treated` (1 from `treatment_year`). Of the 77 ever-treated
  segments:
  - 45 are treated during the panel, staggered across 2004-2017 (12 segments
    in 2015).
  - 14 were treated before 2000, so they are always treated in the panel.
    They contribute no within-segment variation, so drop them from event
    studies or make the reason for keeping them explicit.
  - 18 have no year (`treatment_year_missing == 1`, `treated` is `NA`). Drop
    them from both the treated group and the controls.
- **Seasonal segments** (`seasonal_segment == 1`, 35 segments) are not treated
  and are not studied: the project covers permanent pedestrianization only.
  Keep them, and addresses within 200 m of them, out of the controls.
- **`permanent_year`** differs from `treatment_year` for temporary-to-permanent
  projects. Treatment is dated by `treatment_year` (the pilot year); those
  projects stay treated.
- **Staggered adoption.** Two-way FE with already-treated units as controls is
  biased under heterogeneous effects. Use `fixest::sunab(treatment_year, year)`
  (Sun-Abraham) for event studies, and code never-treated segments with a
  `treatment_year` outside the panel (e.g. 10000), per the `sunab` docs.
  Report plain TWFE only as a comparison.
- **Permit outcomes** (`permits_total`, `_construction`, `_transformation`,
  `_demolition`, `_certificate`) are `NA` where `permits_observed == 0`:
  other municipalities, Outremont before 2016, Montréal-Nord before 2004, and
  Pierrefonds-Roxboro and Saint-Léonard before 2002. Restrict to
  `permits_observed == 1` and state the sample. Counts are mostly zero, with a
  long right tail (max 78). Consider `fepois()` (Poisson PML) next to OLS on
  levels or `log1p`.
- **Spillovers.** `dist_to_treated_m` gives distance rings (e.g. 0, 0-250,
  250-500, 500-1000 m). Segments close to treated ones are contaminated
  controls. Exclude a buffer, or model the rings explicitly.
- **Few treated units.** With about 45 treated segments, clustered standard
  errors are fragile. Cluster by `ID_TRC` by default and justify it. Also
  report a coarser level (street or borough, via the GeoPackage) or wild
  cluster bootstrap if the result matters.
- **Controls.** The headline design matches addresses 3:1 on the CNN location
  score (`analysis/06_location_score_cnn.R`, then
  `analysis/04_matched_es_addresses.R`), exact on borough, road group and
  pre-period permits. Logit propensity-score matching was dropped
  (2026-12-16); do not reintroduce it without the user asking.

---

## Workflow phases

### Phase 0: Pre-flight report

Before writing analysis code, read `data/README.md` and the panel, and post
this block:

```markdown
## Pre-flight report

**Data:** [files used, date of the last cleaner run (file mtime)]
- Rows / segments / years: [...]
- Variables used: [names, checked against the CSV header]
- Sample: [e.g., permits_observed == 1, drop undated, always-treated and seasonal]
- Treated segments in sample: [n by cohort]; controls: [n]
- Missingness in key variables: [...]

**Task interpretation:** [one sentence]

**Specification plan:** [outcome, estimator, FE, clustering, control group]

**Plan:** [3-5 bullets of the script structure]
```

If a file is missing or a variable is not in the header, stop and ask.

### Phase 1: Setup and loading

1. Create `analysis/NN_name.R` with the header below.
2. Load the panel with `read.csv(..., colClasses = c(ID_TRC = "character"))`
   (or `data.table::fread`), so that `ID_TRC` matches the GeoPackage.
3. Build the estimation sample in one clearly named step, and print its size.

### Phase 2: Descriptives

- Means of the outcomes, treated vs controls, in the pre-period.
- Raw outcome trends by cohort, or treated vs control, over 2000-2017.
- Distribution of the count outcomes (share of zeros, upper quantiles).
- Cohort sizes by `treatment_year`.

Save diagnostic figures to `analysis/output/diagnostics/`. They aren't for the
paper.

### Phase 3: Estimation

- `fixest::feols` / `fepois`, with segment and year FE (`| ID_TRC + year`).
- Event study: `sunab()`, with a stated event window and reference period
  (-1). Plot it with `iplot()` or ggplot from `coeftable()`.
- Build up gradually: baseline, then controls or borough-by-year FE, then
  robustness checks (treatment date, seasonal controls, spillover buffer,
  clustering level).

#### Specification ledger

Append one row per specification to `analysis/spec-ledger.md` as you run it,
including dropped and failed ones. Never edit past rows; a correction is a
new row. **Status** is `kept`, `dropped` or `failed`; **Why** is required for
anything not kept. Escape `|` in formulas as `\|`.

```bash
LEDGER=analysis/spec-ledger.md
[ -f "$LEDGER" ] || printf '%s\n' "# Specification ledger" "" \
  "Every specification estimated, kept or not, appended as it is run. Never edit a past row." "" \
  "| Date | Commit | Script:line | Outcome | Specification | Sample | Status | Why | Estimate |" \
  "|---|---|---|---|---|---|---|---|---|" > "$LEDGER"
REV=$(git rev-parse --short HEAD)
[ -n "$(git status --porcelain -- . ':(exclude)analysis/spec-ledger.md')" ] && REV="$REV-dirty"
printf '| %s | %s ' "$(date +%F)" "$REV" >> "$LEDGER"
cat >> "$LEDGER" <<'EOF'
| analysis/02_event_study.R:40 | permits_total | `fepois(permits_total ~ sunab(treatment_year, year) \| ID_TRC + year, cluster = ~ID_TRC)` | observed, no seasonal/undated/always-treated | kept | main | ... |
EOF
```

### Phase 4: Output for the paper

**Tables:** `fixest::etable(..., tex = TRUE, file = "tables/NAME.tex")` with
coefficients, SEs, stars, N, number of treated segments, FE and cluster rows.
Label variables with `dict =`, not raw column names.

**Figures:** ggplot2 with the shared style in `figures/fig_style.R` (source
it): Latin Modern text, `theme_paper()` or `theme_map()`, the cohort palette
`cohort_colours` (viridis plasma, readable in grayscale), sentence-case axis
labels with units. No titles or captions in the figure: those go in the LaTeX
caption and notes. Save with `save_pdf(plot, "figures/NAME.pdf", height = )`,
which writes a vector PDF at the 6.5in text width with fonts embedded.

### Phase 5: Save and check

1. `saveRDS()` the models and the estimation sample to `analysis/output/`.
2. Run the script end to end from the repository root:
   `Rscript analysis/NN_name.R > analysis/output/NN_name.log 2>&1`.
3. Self-check: sample sizes match the pre-flight report, no `NA` outcomes
   in the estimation sample, the reference period is omitted, and FE absorbed
   observations (singletons) are reported. For a wider review, suggest
   `/code-review`.

---

## Script template

```r
# [Descriptive title]
#
# [What it estimates and on which sample, in two or three lines.]
#
# Run from the repository root, after data/clean_montreal_street_panel.R:
#   Rscript analysis/NN_name.R
#
# Inputs:  data/processed/montreal_street_segment_panel.csv
# Outputs: tables/NAME.tex, figures/NAME.pdf, analysis/output/NN_name.rds

suppressPackageStartupMessages({
  library(dplyr)
  library(fixest)
  library(ggplot2)
})

# ---- Settings ----------------------------------------------------------------

panel_path  <- file.path("data", "processed", "montreal_street_segment_panel.csv")
out_dir     <- file.path("analysis", "output")
event_window <- c(-6, 5)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Data and sample ---------------------------------------------------------

# ---- Descriptives ------------------------------------------------------------

# ---- Estimation --------------------------------------------------------------

# ---- Tables and figures ------------------------------------------------------
```

---

## Important

- **Reproduce, don't guess.** If the user specifies a regression, run exactly
  that, and flag any of the data facts above that it violates.
- **Show the sample.** Print summary statistics and sample counts before any
  regression.
- **Check for problems:** cohorts with one or two segments, collinearity
  between borough FE and treatment, and outliers in the count outcomes.

## Long-running fits

For runs longer than a couple of minutes (Poisson with many FE, bootstrap),
launch with Bash `run_in_background: true`, logging to
`analysis/output/NN_name.log`. Then follow the log with Monitor, e.g.
`tail -f analysis/output/NN_name.log | grep --line-buffered -E "Saved|Error|Execution halted"`,
with a timeout above the expected runtime, and stop the monitor once the job
exits. Don't poll with sleep loops.
