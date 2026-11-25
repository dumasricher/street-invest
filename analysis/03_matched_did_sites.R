# Matched staggered difference-in-differences at the site level: building
# permits within 50 m (or another radius) of pedestrianized segments versus matched
# control segments, for log(1 + permits) in total and by permit type.
#
# Design:
# - Sites are street segments; a site's outcome is the sum of permits on every
#   segment within the area radius of it (itself included), 2000-2017. Sites are kept only
#   if every segment in their area has permit coverage in every year.
# - Treated sites: permanent pedestrianized segments. The cohort G is the first
#   year any permanent pedestrianized segment within the radius (itself included) is
#   pedestrianized, 2004-2017. Sites near an undated or pre-2000 project are
#   dropped.
# - Candidate controls: segments with no pedestrianized segment of either type
#   within max(200 m, radius), so their area holds none (the same pool as 02_matching.R;
#   no further spillover buffer).
# - Matching: logit propensity score on the site segment's covariates (log
#   metro distance, intersection density, 2006 census), the area's street length
#   and its 2000-2003 permits, with borough fixed effects (boroughs with treated
#   sites only). 3:1 nearest neighbour on the logit score, without replacement,
#   caliper 0.2 SD.
# - Estimation as in 01_did_ring_permits.R on the matched sample, with MatchIt
#   weights: Sun-Abraham (fixest::sunab) with never-treated matched controls,
#   site and year FE, cohort-size aggregation to event time, pointwise and
#   sup-t bands, SEs clustered by 1 km grid cell, and wild cluster restricted
#   bootstrap p-values (Webb weights) for the average ATT and the pre-trends.
# - Neighbouring pedestrianized segments of one project have overlapping
#   areas, so their permits are counted more than once; clustering by grid cell
#   allows for that dependence.
#
# Run from the repository root, after data/clean_montreal_street_panel.R:
#   Rscript analysis/03_matched_did_sites.R        # 50 m areas
#   Rscript analysis/03_matched_did_sites.R 200    # 200 m areas
# The area radius (metres) sets the suffix of every output, e.g. _r200.
#
# Inputs:  data/processed/montreal_street_segment_panel.csv
#          data/processed/montreal_street_segments.gpkg
# Outputs: figures/did_matched_sites_r{radius}.pdf,
#          analysis/output/03_matched_did_sites_r{radius}.rds,
#          analysis/output/diagnostics/03_pscore_sites_r{radius}.pdf

suppressPackageStartupMessages({
  library(sf)
  library(data.table)
  library(MatchIt)
  library(fixest)
  library(ggplot2)
})

set.seed(20261125)  # matching ties, sup-t draws and bootstrap weights

# ---- Settings ----------------------------------------------------------------

panel_path    <- file.path("data", "processed", "montreal_street_segment_panel.csv")
segments_path <- file.path("data", "processed", "montreal_street_segments.gpkg")
out_dir       <- file.path("analysis", "output")
diag_dir      <- file.path(out_dir, "diagnostics")
years         <- 2000:2017
pre_years     <- 2000:2003
args          <- commandArgs(trailingOnly = TRUE)
area_radius   <- if (length(args)) as.numeric(args[1]) else 50  # site area, metres
stopifnot(!is.na(area_radius), area_radius > 0)
# Candidate controls: no pedestrianized segment within this (metres), so their
# area holds none.
control_clear <- max(200, area_radius)
suffix        <- sprintf("_r%g", area_radius)
fig_path      <- file.path("figures", paste0("did_matched_sites", suffix, ".pdf"))
match_ratio   <- 3
caliper_sd    <- 0.2    # in SD of the logit propensity score
grid_size     <- 1000   # cluster cells, metres
never         <- 10000  # sunab code for never-treated
event_window  <- c(-6, 8)
att_window    <- 0:5
n_sim         <- 1e5
n_boot        <- 9999
outcomes <- c(
  permits_total          = "All permits",
  permits_transformation = "Transformation (renovation)",
  permits_construction   = "Construction (new building)",
  permits_demolition     = "Demolition",
  permits_certificate    = "Certificate (occupancy)"
)
covariates <- c(
  log_dist_metro    = "Log distance to metro (m)",
  intersections     = "Intersections per km2 (500 m)",
  log_pop_density   = "Log population density, 2006",
  log_income        = "Log median household income, 2006",
  renter_share      = "Renter share, 2006",
  carfree_share     = "Car-free commute share, 2006",
  log_area_length   = sprintf("Log street length within %g m", area_radius),
  pre_log1p_permits = "Mean log(1 + area permits), 2000-2003"
)
dir.create(diag_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Sites -------------------------------------------------------------------

segments <- st_read(segments_path, layer = "segments", quiet = TRUE)
panel <- fread(panel_path, colClasses = c(ID_TRC = "character"),
               select = c("ID_TRC", "year", names(outcomes), "permits_observed"))
panel <- panel[year %in% years]

perm_flag <- segments$ever_treated == 1
ped_flag <- perm_flag | segments$seasonal_segment == 1
perm <- segments[perm_flag, ]
near_perm <- st_is_within_distance(segments, perm, dist = area_radius)
clear <- lengths(st_is_within_distance(segments, segments[ped_flag, ], dist = control_clear)) == 0
first_year <- vapply(near_perm, function(j) {
  y <- perm$treatment_year[j]
  if (length(y) == 0 || anyNA(y)) NA_real_ else min(y)
}, numeric(1))

xy <- st_coordinates(st_centroid(st_geometry(segments)))
site <- data.table(
  ID_TRC = segments$ID_TRC,
  borough = segments$ARR_GCH,
  grid = paste(floor(xy[, 1] / grid_size), floor(xy[, 2] / grid_size), sep = "_"),
  first_year = first_year,
  log_dist_metro = log(segments$dist_metro_m),
  intersections = segments$intersections_per_km2,
  log_pop_density = log(segments$pop_density_2006),
  log_income = log(segments$median_hh_income_2006),
  renter_share = segments$renter_share_2006,
  carfree_share = segments$carfree_commute_share_2006
)
site[, group := fcase(
  perm_flag & !is.na(first_year) & first_year >= 2004 & first_year <= max(years), "treated",
  clear, "control",
  default = "dropped"
)]
cat("Sites before coverage and covariate filters:\n")
print(site[, .N, by = group])
site <- site[group != "dropped"]

# 50 m area of each site: the segments within area_radius (itself included).
area <- st_is_within_distance(segments[match(site$ID_TRC, segments$ID_TRC), ], segments,
                              dist = area_radius)
area <- data.table(site_id = rep(site$ID_TRC, lengths(area)),
                   ID_TRC = segments$ID_TRC[unlist(area)])
always_observed <- panel[, .(full = sum(permits_observed == 1) == length(years)),
                         by = ID_TRC][full == TRUE, ID_TRC]
covered <- area[, .(ok = all(ID_TRC %in% always_observed)), by = site_id][ok == TRUE, site_id]
area <- area[site_id %in% covered]
area_len <- data.table(ID_TRC = segments$ID_TRC, length_m = segments$segment_length_m)[
  area, on = "ID_TRC"][, .(log_area_length = log(sum(length_m)), n_area_segments = .N), by = site_id]

area_panel <- panel[area, on = "ID_TRC", allow.cartesian = TRUE][
  , lapply(.SD, sum), by = .(site_id, year), .SDcols = names(outcomes)]
setnames(area_panel, "site_id", "ID_TRC")
pre <- area_panel[year %in% pre_years, .(pre_log1p_permits = mean(log1p(permits_total))), by = ID_TRC]

site <- site[ID_TRC %in% covered][area_len, on = c(ID_TRC = "site_id"), nomatch = NULL][
  pre, on = "ID_TRC", nomatch = NULL]
n_cov <- site[, .(covered = .N), by = group]
site <- site[complete.cases(site[, names(covariates), with = FALSE])]
cat("\nSites with full permit coverage in the area, then also complete covariates:\n")
print(merge(n_cov, site[, .(complete = .N), by = group], by = "group"))
cat("Area radius:", area_radius, "m. Segments per area (median): treated",
    site[group == "treated", median(n_area_segments)], "; control",
    site[group == "control", median(n_area_segments)], "\n")

treated_boroughs <- site[group == "treated", unique(borough)]
cat("\nTreated sites by borough:\n")
print(site[group == "treated", .N, by = borough][order(-N)])
site <- site[borough %in% treated_boroughs]
site[, `:=`(treat = as.integer(group == "treated"), borough = factor(borough))]

# ---- Matching ----------------------------------------------------------------

m <- matchit(reformulate(c(names(covariates), "borough"), response = "treat"),
             data = as.data.frame(site), method = "nearest", distance = "glm",
             link = "linear.logit", ratio = match_ratio, replace = FALSE,
             caliper = caliper_sd, std.caliper = TRUE)
print(m)
bal <- summary(m, un = TRUE, standardize = TRUE)
smd <- data.table(
  variable = c("distance", names(covariates)),
  label = c("Propensity score (logit)", unname(covariates)),
  smd_before = bal$sum.all[c("distance", names(covariates)), "Std. Mean Diff."],
  smd_after = bal$sum.matched[c("distance", names(covariates)), "Std. Mean Diff."],
  var_ratio_after = bal$sum.matched[c("distance", names(covariates)), "Var. Ratio"]
)
cat("\nBalance: standardized mean differences before and after matching\n")
print(smd, digits = 3)
print(bal$nn)

site[, `:=`(logit_ps = m$distance, weight = m$weights)]
matched <- site[weight > 0]
cat(sprintf("\nMatched: %d treated sites, %d control sites; %d treated dropped by the caliper\n",
            matched[treat == 1, .N], matched[treat == 0, .N], site[treat == 1 & weight == 0, .N]))

ps_plot <- rbind(site[, .(logit_ps, weight = 1, group, stage = "Before matching")],
                 matched[, .(logit_ps, weight, group, stage = "After matching")])
ps_plot[, `:=`(stage = factor(stage, c("Before matching", "After matching")),
               weight = weight / sum(weight)), by = .(stage, group)]
ggsave(file.path(diag_dir, paste0("03_pscore_sites", suffix, ".pdf")),
       ggplot(ps_plot, aes(logit_ps, weight = weight, colour = group, fill = group)) +
         geom_density(alpha = 0.25) + facet_wrap(~stage, scales = "free_y") +
         scale_colour_manual(values = c(treated = "#0d366b", control = "#86b6ef")) +
         scale_fill_manual(values = c(treated = "#0d366b", control = "#86b6ef")) +
         labs(x = "Logit propensity score", y = "Density", colour = NULL, fill = NULL) +
         theme_minimal(base_size = 9) + theme(legend.position = "top"),
       width = 8, height = 4, device = "pdf")

# ---- Estimation sample -------------------------------------------------------

est <- area_panel[matched[, .(ID_TRC, group, grid, borough, weight,
                              cohort = fifelse(treat == 1, first_year, never))],
                  on = "ID_TRC", nomatch = NULL]
est[, rel_time := fifelse(cohort == never, NA_real_, year - cohort)]
log_names <- paste0("log1p_", names(outcomes))
est[, (log_names) := lapply(.SD, log1p), .SDcols = names(outcomes)]
stopifnot(!anyNA(est[, ..log_names]), est[, .N, by = ID_TRC][, all(N == length(years))])
cat(sprintf("\nEstimation sample: %d site-years, %d sites (%d treated, %d control), %d grid clusters (%d with treated sites)\n",
            nrow(est), uniqueN(est$ID_TRC), uniqueN(est[group == "treated", ID_TRC]),
            uniqueN(est[group == "control", ID_TRC]), uniqueN(est$grid),
            uniqueN(est[group == "treated", grid])))
cat("Treated sites by cohort:\n")
print(est[group == "treated", .(sites = uniqueN(ID_TRC)), by = cohort][order(cohort)])
share_zero <- sapply(names(outcomes), function(y) mean(est[[y]] == 0))

# ---- Event study (as in 01_did_ring_permits.R, with matching weights) --------

event_study <- function(model) {
  b_gt <- coef(summary(model, agg = FALSE))
  V_gt <- vcov(model)
  stopifnot(identical(names(b_gt), colnames(V_gt)))
  gt <- data.table(e = as.numeric(sub("^year::(-?[0-9]+):cohort::.*$", "\\1", names(b_gt))),
                   g = as.numeric(sub("^.*:cohort::", "", names(b_gt))))
  used <- est[obs(model)]
  gt <- used[group == "treated", .(n = .N), by = .(g = cohort, e = rel_time)][gt, on = .(g, e)]
  gt[, w := n / sum(n), by = e]
  e <- sort(unique(gt$e))
  W <- t(vapply(e, function(k) fifelse(gt$e == k, gt$w, 0), numeric(nrow(gt))))
  b <- setNames(drop(W %*% b_gt), paste0("year::", e))
  V <- W %*% V_gt %*% t(W)
  stopifnot(isTRUE(all.equal(unname(b), unname(coef(model)[names(b)]))))
  se <- sqrt(diag(V))
  shown <- e >= event_window[1] & e <= event_window[2]
  draws <- MASS::mvrnorm(n_sim, rep(0, sum(shown)), cov2cor(V[shown, shown]))
  crit_sup <- unname(quantile(apply(abs(draws), 1, max), 0.95))
  es <- data.table(e = e, att = b, se = se)[shown] |>
    _[, `:=`(lo = att - 1.96 * se, hi = att + 1.96 * se,
             lo_u = att - crit_sup * se, hi_u = att + crit_sup * se)] |>
    rbind(data.table(e = -1, att = 0, se = 0, lo = 0, hi = 0, lo_u = 0, hi_u = 0))
  setorder(es, e)
  w <- as.numeric(e %in% att_window) / sum(e %in% att_window)
  pre <- which(e < -1 & shown)
  chi2 <- drop(t(b[pre]) %*% solve(V[pre, pre]) %*% b[pre])
  list(es = es, crit_sup = crit_sup, att_avg = sum(w * b), att_avg_se = sqrt(drop(t(w) %*% V %*% w)),
       pre_chi2 = chi2, pre_df = length(pre), pre_p = pchisq(chi2, length(pre), lower.tail = FALSE),
       R_avg = t(w) %*% W, R_pre = W[pre, , drop = FALSE])
}

# WCR bootstrap as in 01, for weighted least squares: FE are partialled out
# with the matching weights, then rows are scaled by sqrt(weight).
wild_boot <- function(model, R, B = n_boot) {
  data <- est[obs(model)]
  nm <- names(model$coefficients)
  e_k <- as.numeric(sub("^year::(-?[0-9]+):cohort::.*$", "\\1", nm))
  g_k <- as.numeric(sub("^.*:cohort::", "", nm))
  X <- vapply(seq_along(nm), function(k) as.numeric(data$cohort == g_k[k] & data$rel_time %in% e_k[k]),
              numeric(nrow(data)))
  dm <- demean(cbind(y = model.matrix(model, type = "lhs"), X), f = data[, .(ID_TRC, year)],
               weights = data$weight) * sqrt(data$weight)
  y <- dm[, 1]; X <- dm[, -1, drop = FALSE]
  A <- solve(crossprod(X))
  b <- drop(A %*% crossprod(X, y))
  stopifnot(max(abs(b - model$coefficients)) < 1e-8)
  P <- R %*% A
  b_r <- b - drop(A %*% t(R) %*% solve(R %*% A %*% t(R), R %*% b))
  u <- y - drop(X %*% b)
  u_r <- y - drop(X %*% b_r)
  cl <- split(seq_len(nrow(data)), data$grid)
  PS <- matrix(sapply(cl, function(i) P %*% crossprod(X[i, , drop = FALSE], u_r[i])), nrow = nrow(R))
  PH <- lapply(cl, function(i) P %*% crossprod(X[i, , drop = FALSE]))
  S <- matrix(sapply(cl, function(i) crossprod(X[i, , drop = FALSE], u_r[i])), nrow = ncol(X))
  wald <- function(num, Z) {
    q <- nrow(num); nb <- ncol(num)
    M <- array(0, c(q, q, nb))
    for (i in seq_len(q)) for (j in i:q) {
      M[i, j, ] <- M[j, i, ] <- Reduce(`+`, lapply(Z, function(z) z[i, ] * z[j, ]))
    }
    if (q == 1) return(num[1, ]^2 / M[1, 1, ])
    vapply(seq_len(nb), function(b) drop(crossprod(num[, b], solve(M[, , b], num[, b]))), numeric(1))
  }
  s0 <- lapply(cl, function(i) P %*% crossprod(X[i, , drop = FALSE], u[i]))
  W0 <- wald(R %*% b, s0)
  v <- matrix(sample(c(-sqrt(1.5), -1, -sqrt(0.5), sqrt(0.5), 1, sqrt(1.5)),
                     length(cl) * B, replace = TRUE), nrow = length(cl))
  num <- PS %*% v
  delta <- A %*% (S %*% v)
  Z <- lapply(seq_along(cl), function(g) PS[, g, drop = FALSE] %*% v[g, , drop = FALSE] - PH[[g]] %*% delta)
  mean(wald(num, Z) >= W0)
}

fits <- lapply(setNames(names(outcomes), names(outcomes)), function(y) {
  m_log <- feols(as.formula(paste0("log1p_", y, " ~ sunab(cohort, year) | ID_TRC + year")),
                 data = est, weights = ~weight, cluster = ~grid)
  es <- event_study(m_log)
  es$boot_p_avg <- wild_boot(m_log, es$R_avg)
  es$boot_p_pre <- wild_boot(m_log, es$R_pre)
  list(m_log = m_log, es = es)
})

summary_tab <- rbindlist(lapply(names(outcomes), function(y) {
  r <- fits[[y]]$es
  data.table(outcome = y, att_log1p = r$att_avg, se_log1p = r$att_avg_se, p_avg_boot = r$boot_p_avg,
             pretrend_p = r$pre_p, pretrend_p_boot = r$boot_p_pre, share_zero = share_zero[[y]])
}))
for (y in names(outcomes)) {
  r <- fits[[y]]$es
  cat(sprintf("\n==== %s ====\nsup-t critical value: %.2f\n", outcomes[[y]], r$crit_sup))
  print(r$es, digits = 3)
}
cat(sprintf("\nSummary, average ATT on log(1 + area permits) over e = %d..%d:\n",
            min(att_window), max(att_window)))
print(summary_tab, digits = 3)

# ---- Figure ------------------------------------------------------------------

ink <- "#3a3a38"
panel_levels <- unname(outcomes)
plot_es <- rbindlist(lapply(names(outcomes), function(y) fits[[y]]$es$es[, outcome := outcomes[[y]]]))
plot_es[, outcome := factor(outcome, levels = panel_levels)]
labels <- summary_tab[, .(
  outcome = factor(outcomes[outcome], levels = panel_levels),
  text = sprintf("Average ATT, years 0-%d: %.3f (SE %.3f)\nWild bootstrap p: ATT %.3f, pre-trends %.3f\nZero in %.0f%% of site-years",
                 max(att_window), att_log1p, se_log1p, p_avg_boot, pretrend_p_boot, 100 * share_zero)
)]
n_treated <- uniqueN(est[group == "treated", ID_TRC])
n_control <- uniqueN(est[group == "control", ID_TRC])

fig <- ggplot(plot_es, aes(e, att)) +
  geom_hline(yintercept = 0, colour = "#9a9a96", linewidth = 0.3) +
  geom_vline(xintercept = -0.5, colour = "#9a9a96", linewidth = 0.3, linetype = "22") +
  geom_errorbar(aes(ymin = lo_u, ymax = hi_u), width = 0, colour = "#86b6ef", linewidth = 0.5) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, colour = "#0d366b", linewidth = 1) +
  geom_point(aes(shape = e == -1), colour = "#0d366b", fill = "white", size = 1.6) +
  geom_text(data = labels, aes(x = event_window[1] - 0.3, y = Inf, label = text),
            hjust = 0, vjust = 1.15, size = 2.4, colour = ink, lineheight = 1.05) +
  facet_wrap(~outcome, ncol = 3, scales = "free_y") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21), guide = "none") +
  scale_x_continuous(breaks = seq(event_window[1], event_window[2], 2)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
  labs(
    title = sprintf("Permits within %g m of pedestrianized streets versus matched control streets, by permit type", area_radius),
    x = sprintf("Years since the first permanent pedestrianization within %g m", area_radius),
    y = sprintf("ATT on log(1 + permits within %g m per year)", area_radius),
    caption = paste0(
      "Sun-Abraham event studies on a propensity-score matched sample (never-treated matched controls), ",
      "site and year fixed effects, matching weights, base year -1 (hollow point).\n",
      "Treated: ", n_treated, " permanent pedestrianized segments, first pedestrianized ",
      min(est$cohort), "-", max(est$cohort[est$cohort != never]), ". Controls: ", n_control,
      " segments with no pedestrianized segment within ", control_clear, " m, matched ", match_ratio,
      ":1 without replacement (caliper ", caliper_sd, " SD of the logit score) on metro distance,\n",
      "intersection density, 2006 census density, income, renter and car-free commute shares, street length ",
      "and 2000-2003 permits within ", area_radius, " m, and borough fixed effects. Outcome: permits on all segments within ", area_radius, " m.\n",
      "Dark bars: pointwise 95% CI; light bars: sup-t uniform 95% band. SEs clustered by 1 km grid cell (",
      uniqueN(est$grid), " clusters, ", uniqueN(est[group == "treated", grid]),
      " with treated sites); p-values from a wild cluster restricted bootstrap with Webb weights, B = ", n_boot, ".\n",
      "Areas with permit coverage in every year 2000-2017. Source: Ville de Montréal, permis de construction; ",
      "2017 pedestrian-street catalog; Statistics Canada 2006 Census; OpenStreetMap."
    )
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    strip.text = element_text(colour = ink, face = "bold", hjust = 0),
    axis.text = element_text(colour = ink, size = 8),
    axis.title = element_text(colour = ink, size = 9),
    plot.title = element_text(size = 11, face = "bold", colour = "#1f1f1e"),
    plot.caption = element_text(size = 7, colour = "#6b6b68", hjust = 0)
  )
ggsave(fig_path, fig, width = 11, height = 7, device = "pdf")

saveRDS(list(matchit = m, balance = smd, fits = fits, summary = summary_tab, sample = est),
        file.path(out_dir, paste0("03_matched_did_sites", suffix, ".rds")))
message("Saved ", fig_path)
