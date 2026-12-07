# Compare the two matchings of the address event study: the headline
# propensity-score matching (`ps`) and the CNN location-score matching
# (`cnn`) of analysis/04_matched_es_addresses.R, on the same candidate sample.
# Permanent treatment only (the seasonal CNN was dropped).
#
# Exhibits (titles and notes belong in LaTeX):
# - figures/cmp_balance.pdf: absolute standardized mean
#   differences of the covariates, before and after each matching
# - figures/cmp_es.pdf: event-study coefficients and pointwise 95%
#   CIs under both matchings, overlaid
# - figures/cmp_map_controls.pdf: treated addresses and the
#   matched controls under each matching
# - figures/cmp_location_score.pdf: logit location score of
#   treated addresses and candidate controls, before matching and after each
#   matching
# The three checks fixed before seeing post-period estimates are printed
# together: (1) higher held-out AUC for the location score, (2) balance at
# least as good (max |SMD| after matching, covariates only), (3) flatter
# pre-trends (higher pre-trend bootstrap p).
# The ps balance is also reported over the enlarged balance set of script
# 04's cnn run (covariates + buildings of each use within 50 m of the
# address).
# Use bands (issue #7), when the bands18 run of script 04 exists: the live
# location score (`old`: 13 bands, no use bands) and the dropped use-band
# score (`new`: 18 bands) are compared on held-out AUC, max |SMD| after
# matching over the enlarged balance set and pre-trend bootstrap p (reported
# only). Each run's band count is checked from its 04 rds, so the comparison
# cannot silently be 13 vs 13. The rds holds this as `score_comparison`
# (metric x ps/old/new), `max_smd_driver` and the 18-band score's 06
# stability statistics `cnn_stats`, read by
# analysis/checks/check_use_bands_decision.R.
#
# Run from the repository root, after script 06 (both band sets) and the runs
# of script 04:
#   Rscript analysis/04_matched_es_addresses.R permanent all ps
#   Rscript analysis/04_matched_es_addresses.R permanent all cnn
#   Rscript analysis/04_matched_es_addresses.R permanent all cnn bands18  # optional
#   Rscript analysis/07_compare_matching.R permanent
#
# Inputs:  analysis/output/04_matched_es_addresses[_cnn][_bands18].rds,
#          analysis/output/06_location_score_cnn_bands18.rds (with bands18),
#          data/processed/address_points.gpkg,
#          data/processed/montreal_street_segments.gpkg
# Outputs: the four figures above, analysis/output/07_compare_matching.rds

suppressPackageStartupMessages({
  library(sf)
  library(data.table)
  library(MatchIt)
  library(ggplot2)
})
source(file.path("figures", "fig_style.R"))

# ---- Settings ----------------------------------------------------------------

args <- commandArgs(TRUE)
treatment <- if (length(args) >= 1) args[1] else "permanent"
if (treatment != "permanent") stop("permanent treatment only (the seasonal CNN was dropped)")
suffix <- ""
out_dir <- file.path("analysis", "output")
fig_dir <- "figures"
points_path   <- file.path("data", "processed", "address_points.gpkg")
segments_path <- file.path("data", "processed", "montreal_street_segments.gpkg")
map_margin <- 500  # metres around the matched addresses
matching_labels <- c(ps = "Propensity-score matching", cnn = "Location-score matching")

read_run <- function(s) {
  path <- file.path(out_dir, paste0("04_matched_es_addresses", suffix, s, ".rds"))
  if (!file.exists(path)) stop("Missing ", path, "; run analysis/04_matched_es_addresses.R first")
  readRDS(path)
}
runs <- lapply(c(ps = "", cnn = "_cnn"), read_run)
use_vars <- grep("^use_.*_50m$", runs$cnn$balance$variable, value = TRUE)
stopifnot(identical(runs$ps$matching, "ps"), identical(runs$cnn$matching, "cnn"),
          identical(runs$cnn$score_tag, ""), identical(runs$cnn$score_bands, 13L),
          setequal(runs$ps$sample$ID_ADRESSE, runs$cnn$sample$ID_ADRESSE),
          length(use_vars) == 5)
# The dropped 18-band (use-band) score, if its run of script 04 exists.
bands18_path <- file.path(out_dir, paste0("04_matched_es_addresses", suffix, "_cnn_bands18.rds"))
compare_bands <- file.exists(bands18_path)
cnn_stats <- NULL
if (compare_bands) {
  bands18 <- readRDS(bands18_path)
  cnn_stats <- readRDS(file.path(out_dir, "06_location_score_cnn_bands18.rds"))[[treatment]]$stats
  stopifnot(identical(bands18$matching, "cnn"), identical(bands18$score_tag, "bands18"),
            identical(bands18$score_bands, 18L),
            setequal(bands18$sample$ID_ADRESSE, runs$cnn$sample$ID_ADRESSE),
            identical(bands18$balance$variable, runs$cnn$balance$variable),
            !is.null(cnn_stats), cnn_stats$n_bands == 18)
} else {
  cat("No", basename(bands18_path), "run: skipping the 13-band vs 18-band score comparison\n")
}

# Enlarged balance for the ps matching: the same MatchIt summary as script
# 04's cnn mode, with the 50 m use counts as additional variables.
uses <- runs$cnn$sample[match(runs$ps$sample$ID_ADRESSE, ID_ADRESSE), use_vars, with = FALSE]
bal_ps <- summary(runs$ps$matchit, un = TRUE, standardize = TRUE, addlvariables = as.data.frame(uses))
ps_use_rows <- data.table(
  variable = use_vars, label = runs$cnn$balance[match(use_vars, variable), label],
  smd_before = bal_ps$sum.all[use_vars, "Std. Mean Diff."],
  smd_after = bal_ps$sum.matched[use_vars, "Std. Mean Diff."],
  var_ratio_after = bal_ps$sum.matched[use_vars, "Var. Ratio"])
stopifnot(isTRUE(all.equal(bal_ps$sum.matched[runs$ps$balance$variable[-1], "Std. Mean Diff."],
                           runs$ps$balance$smd_after[-1], check.attributes = FALSE)))
runs$ps$balance <- rbind(runs$ps$balance, ps_use_rows)

# ---- Checks ------------------------------------------------------------------

covariate_rows <- function(r) r$balance[-1][!variable %in% use_vars]
max_smd <- function(r) max(abs(covariate_rows(r)$smd_after))  # covariates only, as in issue #5
max_smd_enlarged <- function(r) max(abs(r$balance$smd_after[-1]))
main_row <- function(r) r$summary[sample == "main"]
auc <- runs$cnn$auc
checks <- data.table(
  check = c("Held-out AUC", "Max |SMD| after matching", "Pre-trend bootstrap p"),
  ps = c(auc[score == "Propensity score (logit)", auc_heldout], max_smd(runs$ps),
         main_row(runs$ps)$pretrend_p_boot),
  cnn = c(auc[score == "Location score", auc_heldout], max_smd(runs$cnn),
          main_row(runs$cnn)$pretrend_p_boot)
)
checks[, cnn_better := c(cnn[1] > ps[1], cnn[2] <= ps[2], cnn[3] > ps[3])]
counts <- rbindlist(lapply(runs, function(r) r$sample[, .(
  treated_matched = sum(treat == 1 & weight > 0), treated_unmatched = sum(treat == 1 & weight == 0),
  controls_matched = sum(treat == 0 & weight > 0))]), idcol = "matching")
estimates <- rbindlist(lapply(runs, main_row), idcol = "matching")
pre_flat <- rbindlist(lapply(runs, function(r) r$sa$es$es[e < -1, .(mean_abs_pre = mean(abs(att)))]),
                      idcol = "matching")
cat(sprintf("Treatment: %s\n\nMatched samples:\n", treatment))
print(counts)
cat("\nEstimates (main sample):\n")
print(estimates[pre_flat, on = "matching"], digits = 3)
cat("\nPre-registered checks (cnn_better = the location score passes):\n")
print(checks, digits = 3)
if (!is.null(runs$cnn$seed2)) {
  cat("\nSecond-seed location scores:\n")
  print(runs$cnn$seed2, digits = 3)
}

# Live 13-band score (old) vs dropped 18-band use-band score (new), issue #7.
score_comparison <- max_smd_driver <- counts_all <- estimates_all <- NULL
if (compare_bands) {
  all_runs <- list(ps = runs$ps, old = runs$cnn, new = bands18)
  score_auc <- function(r) r$auc[score == "Location score", auc_heldout]
  score_comparison <- data.table(
    metric = c("auc_heldout", "max_abs_smd_enlarged", "max_abs_smd_covariates", "pretrend_boot_p"),
    ps = c(auc[score == "Propensity score (logit)", auc_heldout], max_smd_enlarged(runs$ps),
           max_smd(runs$ps), main_row(runs$ps)$pretrend_p_boot),
    old = c(score_auc(runs$cnn), max_smd_enlarged(runs$cnn), max_smd(runs$cnn),
            main_row(runs$cnn)$pretrend_p_boot),
    new = c(score_auc(bands18), max_smd_enlarged(bands18), max_smd(bands18),
            main_row(bands18)$pretrend_p_boot))
  max_smd_driver <- rbindlist(lapply(all_runs, function(r)
    r$balance[-1][which.max(abs(smd_after)), .(variable, label, smd_after)]), idcol = "matching")
  counts_all <- rbindlist(lapply(all_runs, function(r) r$sample[, .(
    treated_matched = sum(treat == 1 & weight > 0), treated_unmatched = sum(treat == 1 & weight == 0),
    controls_matched = sum(treat == 0 & weight > 0))]), idcol = "matching")
  estimates_all <- rbindlist(lapply(all_runs, function(r) r$summary), idcol = "matching")
  cat("\nOld (live, 13 bands) vs new (use bands, 18 bands, dropped) location score, enlarged balance set:\n")
  print(score_comparison, digits = 3)
  cat("\nCovariate with the max |SMD| after matching:\n")
  print(max_smd_driver, digits = 3)
  cat("\nMatched samples and estimates (main and no-new-construction samples):\n")
  print(counts_all)
  print(estimates_all, digits = 3)
  cat("\nNew (18-band) score, script 06 (segments): same-seed fold-1 max abs diff, AUC by seed,",
      "seed correlation\n")
  print(cnn_stats, digits = 3)
}

# ---- Balance -----------------------------------------------------------------

bal <- rbindlist(lapply(runs, function(r) r$balance[-1]), idcol = "matching")
bal <- rbind(bal[matching == "cnn", .(label, matching = "Before matching", smd = abs(smd_before))],
             bal[, .(label, matching = matching_labels[matching], smd = abs(smd_after))])
bal[, `:=`(matching = factor(matching, c("Before matching", matching_labels)),
           label = factor(label, rev(unique(runs$cnn$balance$label[-1]))))]
fig_bal <- ggplot(bal, aes(smd, label, colour = matching, shape = matching)) +
  geom_vline(xintercept = 0.1, colour = border_colour, linewidth = 0.3, linetype = "22") +
  geom_point(size = 1.8) +
  scale_colour_manual(values = setNames(c(border_colour, control_colour, treated_colour),
                                        levels(bal$matching))) +
  scale_shape_manual(values = setNames(c(1, 16, 17), levels(bal$matching))) +
  labs(x = "Absolute standardized mean difference", y = NULL, colour = NULL, shape = NULL) +
  theme_paper() + theme(legend.position = "top")
save_pdf(fig_bal, file.path(fig_dir, paste0("cmp_balance", suffix, ".pdf")), height = 4)

# ---- Event study -------------------------------------------------------------

es <- rbindlist(lapply(runs, function(r) r$sa$es$es), idcol = "matching")
es[, matching := factor(matching_labels[matching], matching_labels)]
dodge <- position_dodge(width = 0.4)
fig_es <- ggplot(es, aes(e, att, colour = matching, shape = matching)) +
  geom_hline(yintercept = 0, colour = border_colour, linewidth = 0.3) +
  geom_vline(xintercept = -0.5, colour = border_colour, linewidth = 0.3, linetype = "22") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.6, position = dodge) +
  geom_point(size = 1.6, position = dodge) +
  scale_colour_manual(values = setNames(c(control_colour, treated_colour), matching_labels)) +
  scale_shape_manual(values = setNames(c(16, 17), matching_labels)) +
  scale_x_continuous(breaks = seq(min(es$e), max(es$e), 2)) +
  labs(x = "Years since pedestrianization", y = "ATT on P(renovation permit in the year)",
       colour = NULL, shape = NULL) +
  theme_paper() + theme(legend.position = "top")
save_pdf(fig_es, file.path(fig_dir, paste0("cmp_es", suffix, ".pdf")), height = 3.6)

# ---- Map ---------------------------------------------------------------------

pts <- st_read(points_path, layer = "address_points", quiet = TRUE)
xy <- data.table(ID_ADRESSE = pts$ID_ADRESSE, st_coordinates(pts))
matched <- rbindlist(lapply(runs, function(r) r$sample[weight > 0, .(ID_ADRESSE, treat)]),
                     idcol = "matching")
matched <- xy[matched, on = "ID_ADRESSE"]
matched[, `:=`(matching = factor(matching_labels[matching], matching_labels),
               role = factor(ifelse(treat == 1, "Treated", "Matched control"),
                             c("Matched control", "Treated")))]
box <- c(xmin = min(matched$X) - map_margin, xmax = max(matched$X) + map_margin,
         ymin = min(matched$Y) - map_margin, ymax = max(matched$Y) + map_margin)
segments <- st_read(segments_path, layer = "segments", quiet = TRUE)
streets <- st_crop(st_geometry(segments), st_bbox(box, crs = st_crs(segments)))
fig_map <- ggplot() +
  geom_sf(data = streets, colour = street_colour, linewidth = 0.15) +
  geom_point(data = matched[order(role)], aes(X, Y, colour = role), size = 0.35, alpha = 0.8) +
  facet_wrap(~matching) +
  scale_colour_manual(values = c(`Matched control` = control_colour, Treated = treated_colour)) +
  coord_sf(xlim = box[c("xmin", "xmax")], ylim = box[c("ymin", "ymax")], expand = FALSE,
           datum = NA) +
  guides(colour = guide_legend(override.aes = list(size = 2))) +
  labs(colour = NULL) +
  theme_map() + theme(legend.position = "top", strip.text = element_text(size = base_size))
save_pdf(fig_map, file.path(fig_dir, paste0("cmp_map_controls", suffix, ".pdf")), height = 4.2)

# ---- Location score distribution ----------------------------------------------

cand <- runs$cnn$sample[, .(ID_ADRESSE, treat, logit_location_score, w_cnn = weight)]
cand[runs$ps$sample, on = "ID_ADRESSE", w_ps := i.weight]
dens <- rbind(
  cand[, .(score = logit_location_score, w = 1, treat, stage = "Before matching")],
  cand[w_ps > 0, .(score = logit_location_score, w = w_ps, treat, stage = matching_labels[["ps"]])],
  cand[w_cnn > 0, .(score = logit_location_score, w = w_cnn, treat, stage = matching_labels[["cnn"]])]
)
dens[, `:=`(group = factor(ifelse(treat == 1, "Treated", "Candidate or matched control"),
                           c("Candidate or matched control", "Treated")),
            stage = factor(stage, c("Before matching", matching_labels)))]
dens[, w := w / sum(w), by = .(stage, group)]
fig_dens <- ggplot(dens, aes(score, weight = w, colour = group, fill = group)) +
  geom_density(alpha = 0.25, linewidth = 0.4) +
  facet_wrap(~stage, scales = "free_y") +
  scale_colour_manual(values = c(`Candidate or matched control` = control_colour, Treated = treated_colour)) +
  scale_fill_manual(values = c(`Candidate or matched control` = control_colour, Treated = treated_colour)) +
  labs(x = "Logit location score", y = "Density", colour = NULL, fill = NULL) +
  theme_paper() + theme(legend.position = "top")
save_pdf(fig_dens, file.path(fig_dir, paste0("cmp_location_score", suffix, ".pdf")), height = 2.8)

saveRDS(list(checks = checks, counts = counts, estimates = estimates, pre_flat = pre_flat,
             auc = auc, seed2 = runs$cnn$seed2, balance = bal, es = es,
             score_comparison = score_comparison, max_smd_driver = max_smd_driver,
             counts_all = counts_all, estimates_all = estimates_all, cnn_stats = cnn_stats,
             auc_new = if (compare_bands) bands18$auc, seed2_new = if (compare_bands) bands18$seed2),
        file.path(out_dir, paste0("07_compare_matching", suffix, ".rds")))
