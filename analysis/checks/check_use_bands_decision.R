# Decision check for the use-band location score (issue #7): applies the rule
# pre-registered in analysis/spec-ledger.md (2026-12-03, commit 0185712) to the
# output of analysis/07_compare_matching.R and prints KEEP or DROP.
# Keep the 18-band (use-band) score in place of the 13-band score only if all
# hold, on ADDRESSES, permanent, all:
#   (1) held-out AUC not lower than the 13-band score's;
#   (2) max abs SMD after matching over the enlarged balance set (covariates +
#       buildings of each use within 50 m) lower than the 13-band score's;
#   (3) the same-seed fold-1 rerun reproduces (max abs difference 0);
#   (4) seed 1 vs seed 2 logit-score Pearson correlation >= 0.8.
# Pre-trend bootstrap p is printed, not used to decide.
#
# Run from the repository root, after analysis/06_location_score_cnn.R, both
# cnn runs of analysis/04_matched_es_addresses.R (new score, and the 13-band
# score with the `bands13` argument) and
#   Rscript analysis/07_compare_matching.R permanent
#   Rscript analysis/checks/check_use_bands_decision.R

suppressPackageStartupMessages(library(data.table))

res <- readRDS(file.path("analysis", "output", "07_compare_matching.rds"))
if (is.null(res$score_comparison) || is.null(res$cnn_stats)) {
  stop("07_compare_matching.rds has no old-vs-new score comparison; rerun analysis/07_compare_matching.R")
}
cmp <- res$score_comparison
st <- res$cnn_stats
stopifnot(st$n_bands == 18, all(c("auc_heldout", "max_abs_smd_enlarged", "pretrend_boot_p") %in% cmp$metric))
get <- function(metric, col) cmp[[col]][cmp$metric == metric]

tab <- data.table(
  criterion = c("(1) Held-out AUC, new >= old",
                "(2) Max |SMD| enlarged set, new < old",
                "(3) Same-seed fold-1 max abs diff == 0",
                "(4) Seed 1 vs seed 2 Pearson >= 0.8"),
  expected = c(sprintf(">= %.3f", get("auc_heldout", "old")),
               sprintf("< %.3f", get("max_abs_smd_enlarged", "old")),
               "== 0", ">= 0.800"),
  got = c(sprintf("%.3f", get("auc_heldout", "new")),
          sprintf("%.3f", get("max_abs_smd_enlarged", "new")),
          sprintf("%.2e", st$rep_diff), sprintf("%.3f", st$cor_pearson)),
  pass = c(get("auc_heldout", "new") >= get("auc_heldout", "old"),
           get("max_abs_smd_enlarged", "new") < get("max_abs_smd_enlarged", "old"),
           st$rep_diff == 0, st$cor_pearson >= 0.8)
)
print(tab)
cat(sprintf("\nReported, not used to decide: pre-trend bootstrap p old %.3f, new %.3f\n",
            get("pretrend_boot_p", "old"), get("pretrend_boot_p", "new")))
if (!is.null(res$max_smd_driver)) {
  cat("Covariate with the max |SMD| after matching:\n")
  print(res$max_smd_driver, digits = 3)
}
decision <- if (all(tab$pass)) "KEEP" else "DROP"
cat(sprintf("\nDecision: %s (%d of 4 criteria pass)\n", decision, sum(tab$pass)))
