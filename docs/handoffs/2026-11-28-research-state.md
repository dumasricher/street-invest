# Handoff: street-invest research work (pedestrianization → local investment, Montreal)

Repo: `~/Documents/UBC/Winter Term 1/street-invest` (GitHub `dumasricher/street-invest`).
Branch: `main`, 3 commits ahead of `origin/main`, **not pushed** (push only when asked).
This handoff covers the research/analysis work; the later mattpocock-skills setup is done and committed (`a1b1f14`), ignore it.

## Read first (don't duplicate; they're authoritative)

- `data/README.md`: every input, output file, variable, matching rule, treatment definition, `building_use`.
- `analysis/spec-ledger.md`: every specification run, with estimates. Append-only.
- `text/project_proposal.tex`: research objective (permits + estimated $ intensity, matched DiD, heterogeneity by building type and distance).
- `.claude/skills/data-analysis/SKILL.md`: project R conventions and constraints.
- Commits `324395b` (matched address event study) and `337f187` (seasonal + business/residential splits, `building_use`).

## Project rules (from the user)

- Work and commit directly on `main`; no branches or PRs unless asked. Commit/push only when asked.
- Data is built only in `data/` scripts; analysis scripts never clean raw data.
- Ask before installing R packages. Use subagents only for genuinely independent parallel parts.
- Commit trailer: `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

## Current state of results

Main script: `analysis/04_matched_es_addresses.R [permanent|seasonal] [all|residential|business]`
(3:1 NN matching exact on borough/road group/yearly 2000–03 renovation/pre-permit, Mahalanobis in a 0.2 SD PS caliper; weighted Sun–Abraham; WCR Webb bootstrap B=9999 on 1 km grid clusters). Figures in `figures/es_addresses_renovation*.pdf`; logs in `analysis/output/` (gitignored).

Headline: only the full-sample permanent effect is borderline (ATT −0.031, boot p 0.027); seasonal and all four use subsamples are insignificant; pre-period coefficients are consistently negative (year −1 spike), so identification is fragile. Numbers are in the ledger.

## Open threads / candidate next steps (none started)

1. **Short post-period**: 23 of 45 dated treated segments are 2015–2017 cohorts; the catalog is a 2017 snapshot while permits run to 2026. Find a newer pedestrian-street catalog and extend the panel to ~2024.
2. **Treatment QA**: 20 of 53 projects flagged `needs_review` (`data/processed/pedestrianization_manual_review.csv`); 18 segments undated; `data/pedestrianization_manual_mappings.csv` not created yet.
3. **Intensity outcome from the proposal is unbuilt**: classify permit `nature_travaux` text (façade, fit-out, extension, condo conversion, unit change via `nb_logements`).
4. **Property roll** ("Unités d'évaluation foncière", donnees.montreal.ca, CSV ~73 MB, current snapshot only, no assessed values): CUBF land use, year built, units, storeys, floor area. Better `building_use` than the pre-2004-permit classifier (covers only ~23% of addresses), but post-treatment.
5. **Gentrification extension** (user asked about it): add 2001/2011/2016/2021 census DAs; outcomes like condo conversion, unit reductions, retail churn; stacked/long-difference design; heterogeneity by 2006 income/renter share. Literature list was given in chat (Helms 2003 JUE; Rossi-Hansberg, Sarte & Owens 2010 JPE; Diamond & McQuade 2019 JPE; Asquith, Mast & Reed 2023 REStat; Autor, Palmer & Pathak 2014 JPE; Glaeser, Luca & Moszkowski 2023 RSUE; etc.). Verify citations before use.
6. **Identification**: not-yet-treated controls (`PROGRAMME == "Oui"` cohorts), matching on pre-trends, seasonal/temporary placebos. Proposal promises a CNN control method that the repo doesn't implement; reconcile.
7. **Phase-gap measure**: offered to add `ANNEE_IMPLANTATION_2 − _1` to the cleaner (permanent mean 3.4 yrs over 5 projects; temp→perm mean 2.2 yrs over 6); user never answered.
8. **Housekeeping**: root `README.md` outdated (only describes script 01); proposal says permits from 1900 (actually 1990); LaTeX build files committed under `text/`; stray untracked `figures/.Rhistory`; inconsistent output names (`..._business.rds` vs `..._permanent_business.log`); `analysis/output` ~1.1 GB of `.rds`.

No task is in flight; wait for the user to pick one.

## Environment gotchas

- R source builds need the Homebrew gfortran path (see the auto-memory note).
- Raw data in Git LFS (`git lfs pull` if a file is a pointer). Cleaners take ~10 and ~8 minutes; run long jobs in background with a log.
- Render PDFs to check figures: `sips -s format png fig.pdf --out <scratch>.png`.

## Suggested skills

- `data-analysis`: for any new regression, event study or figure (project conventions, ledger rows).
- `mattpocock-skills:research`: for the newer pedestrian catalog, property roll details, or verifying the gentrification literature.
- `mattpocock-skills:grilling`: to stress-test the identification strategy or the gentrification design before building it.
- `mattpocock-skills:to-tickets`: to turn the open threads above into GitHub issues, if the user wants them tracked.
