# Regression check: the default (`ps`) permanent, full-sample run of
# analysis/04_matched_es_addresses.R must reproduce the headline recorded in
# analysis/spec-ledger.md (2026-11-26, commit f1cc4bc): 698 treated matched
# (19 unmatched), 2,035 matched controls, max |SMD| 0.076, average ATT -0.031,
# ATT bootstrap p 0.027, pre-trend bootstrap p 0.092.
#
# Run from the repository root, after `Rscript analysis/04_matched_es_addresses.R`:
#   Rscript analysis/checks/check_headline_ps.R

suppressPackageStartupMessages(library(data.table))

res <- readRDS(file.path("analysis", "output", "04_matched_es_addresses.rds"))
addr <- res$sample
main <- res$summary[sample == "main"]
got <- c(
  treated_matched = addr[treat == 1 & weight > 0, .N],
  treated_unmatched = addr[treat == 1 & weight == 0, .N],
  controls_matched = addr[treat == 0 & weight > 0, .N],
  max_abs_smd = round(max(abs(res$balance$smd_after[-1])), 3),
  att = round(main$att, 3),
  att_boot_p = round(main$p_att_boot, 3),
  pretrend_boot_p = round(main$pretrend_p_boot, 3)
)
expected <- c(treated_matched = 698, treated_unmatched = 19, controls_matched = 2035,
              max_abs_smd = 0.076, att = -0.031, att_boot_p = 0.027, pretrend_boot_p = 0.092)
print(rbind(expected, got))
bad <- names(expected)[abs(got[names(expected)] - expected) > 1e-9]
if (length(bad)) stop("Headline not reproduced: ", paste(bad, collapse = ", "))
message("Headline reproduced")
