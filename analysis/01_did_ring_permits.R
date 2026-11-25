# Staggered difference-in-differences: building permits near pedestrianized
# streets, inner ring (within 200 m) versus outer ring (1-2 km), for log(1 +
# permits) in total and by permit type. The treatment is either permanent
# pedestrianization (default) or seasonal (summer) pedestrianization.
#
# Design, following Baker et al. (2026, JEL), section 5.2:
# - Units are street segments, 2000-2017, balanced on permit coverage.
# - Treated: segments within 200 m of a pedestrianized segment of the chosen
#   type. The cohort G is the first year any such segment within 200 m is
#   pedestrianized (from 2004). Treatment is absorbing from G. Segments exposed
#   before 2000 or near an undated project are dropped.
# - Comparison: never-treated segments 1-2 km from every segment of the chosen
#   type (assumption PT-GT-NEV), and more than 200 m from the other type.
#   Segments 200 m-1 km away are a buffer and are dropped.
# - Seasonal run only: treated segments within 200 m of a permanent
#   pedestrianization are dropped, so the estimate is not a mix of the two.
# - ATT(g, t) by Sun and Abraham (2021) via fixest::sunab, which equals the
#   Callaway-Sant'Anna never-treated estimator (guide, eq. 28-29), base period
#   g - 1. Aggregated to event time with cohort-size weights (eq. 31), with
#   pointwise and sup-t uniform 95% bands, and a simple average over e = 0..5.
# - Outcomes are log(1 + permits), so parallel trends are imposed on that
#   scale. Most segment-years have no permit, so log(1 + y) is not a percent
#   change; Poisson PML ATTs (proportional, defined with zeros) are printed in
#   the log for comparison.
# - Standard errors clustered by 1 km grid cell: ring segments around the same
#   project share one treatment shock.
# - With few treated clusters, inference on the average ATT and the joint
#   pre-trend test uses a wild cluster restricted bootstrap (Webb weights).
#
# Run from the repository root, after data/clean_montreal_street_panel.R:
#   Rscript analysis/01_did_ring_permits.R            # permanent
#   Rscript analysis/01_did_ring_permits.R seasonal   # seasonal
# Optional radii (metres): treated radius, then the comparison ring, e.g.
#   Rscript analysis/01_did_ring_permits.R permanent 50 50 200
# Non-default radii add a suffix such as _r50_c50-200 to every output.
#
# Inputs:  data/processed/montreal_street_segment_panel.csv
#          data/processed/montreal_street_segments.gpkg
# Outputs: figures/did_ring_permits{,_seasonal}.pdf,
#          analysis/output/01_did_ring_permits{,_seasonal}.rds,
#          analysis/output/diagnostics/01_raw_trends{,_seasonal}.pdf

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(data.table)
  library(fixest)
  library(ggplot2)
})

set.seed(20261123)  # sup-t critical values are simulated
`%||%` <- function(x, y) if (is.null(x)) y else x  # base only from R 4.4

# ---- Settings ----------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
treatment <- match.arg(if (length(args)) args[1] else "permanent", c("permanent", "seasonal"))
radii <- if (length(args) >= 4) as.numeric(args[2:4]) else c(200, 1000, 2000)
stopifnot(!anyNA(radii), radii[1] <= radii[2], radii[2] < radii[3])
suffix <- paste0(if (treatment == "seasonal") "_seasonal" else "",
                 if (!identical(radii, c(200, 1000, 2000)))
                   sprintf("_r%g_c%g-%g", radii[1], radii[2], radii[3]) else "")
panel_path    <- file.path("data", "processed", "montreal_street_segment_panel.csv")
segments_path <- file.path("data", "processed", "montreal_street_segments.gpkg")
out_dir       <- file.path("analysis", "output")
diag_dir      <- file.path(out_dir, "diagnostics")
fig_path      <- file.path("figures", paste0("did_ring_permits", suffix, ".pdf"))
years         <- 2000:2017
inner_radius  <- radii[1]       # treated ring, metres (default 200)
outer_ring    <- radii[2:3]     # comparison ring, metres (default 1-2 km)
other_buffer  <- 200            # controls must be farther than this from the other treatment type
grid_size     <- 1000           # cluster cells, metres
never         <- 10000          # sunab code for never-treated
event_window  <- c(-6, 8)       # event times shown in the figure
att_window    <- 0:5            # event times averaged into the summary ATT
n_sim         <- 1e5            # draws for the sup-t critical value
n_boot        <- 9999           # wild cluster bootstrap draws
# "1-2 km" or "50-200 m", for labels
ring_label <- if (outer_ring[1] >= 1000) sprintf("%g-%g km", outer_ring[1] / 1000, outer_ring[2] / 1000) else
  sprintf("%g-%g m", outer_ring[1], outer_ring[2])
outcomes <- c(
  permits_total          = "All permits",
  permits_transformation = "Transformation (renovation)",
  permits_construction   = "Construction (new building)",
  permits_demolition     = "Demolition",
  permits_certificate    = "Certificate (occupancy)"
)
# Poisson comparison only where events are common enough: with 97-99% zeros,
# cohort-period cells without any permit make Poisson estimates diverge.
pois_outcomes <- c("permits_total", "permits_transformation")
dir.create(diag_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Data and sample ---------------------------------------------------------

segments <- st_read(segments_path, layer = "segments", quiet = TRUE)
panel <- fread(panel_path, colClasses = c(ID_TRC = "character"),
               select = c("ID_TRC", "year", names(outcomes), "permits_observed"))

# Exposure: pedestrianized segments of the chosen type ("own") within the
# inner radius. "other" is the other type.
own_flag <- if (treatment == "permanent") segments$ever_treated == 1 else segments$seasonal_segment == 1
other_flag <- if (treatment == "permanent") segments$seasonal_segment == 1 else segments$ever_treated == 1
ped <- segments[own_flag, ]
ped$treatment_year <- if (treatment == "permanent") ped$treatment_year else ped$seasonal_year
near <- st_is_within_distance(segments, ped, dist = inner_radius)
near_other <- lengths(st_is_within_distance(segments, segments[other_flag, ], dist = inner_radius)) > 0
exposure <- data.table(
  ID_TRC = segments$ID_TRC,
  n_near = lengths(near),
  any_undated = vapply(near, function(j) any(is.na(ped$treatment_year[j])), logical(1)),
  first_year = vapply(near, function(j) {
    y <- ped$treatment_year[j]
    if (length(y) == 0 || all(is.na(y))) NA_real_ else min(y, na.rm = TRUE)
  }, numeric(1))
)

xy <- st_coordinates(st_centroid(st_geometry(segments)))
seg <- data.table(
  ID_TRC = segments$ID_TRC,
  dist_own = if (treatment == "permanent") segments$dist_to_treated_m else segments$dist_to_seasonal_m,
  dist_other = if (treatment == "permanent") segments$dist_to_seasonal_m else segments$dist_to_treated_m,
  is_other = other_flag,
  near_other = near_other,
  length_m = segments$segment_length_m,
  borough = segments$ARR_GCH,
  grid = paste(floor(xy[, 1] / grid_size), floor(xy[, 2] / grid_size), sep = "_")
)[exposure, on = "ID_TRC"]

seg[, group := fcase(
  n_near > 0 & !is_other & !any_undated & first_year >= min(years) &
    (treatment == "permanent" | !near_other), "treated",
  n_near > 0, "dropped: exposed before 2000, undated, or other type",
  dist_own > outer_ring[1] & dist_own <= outer_ring[2] &
    !is_other & dist_other > other_buffer, "control",
  default = "dropped: buffer, beyond comparison ring or near other type"
)]
cat("Treatment:", treatment, "\n")
seg[, cohort := fifelse(group == "treated", first_year, never)]
print(seg[, .N, by = group])

always_observed <- panel[year %in% years,
                         .(full = sum(permits_observed == 1) == length(years)),
                         by = ID_TRC][full == TRUE, ID_TRC]
est <- panel[year %in% years & ID_TRC %in% always_observed] |>
  merge(seg[group %in% c("treated", "control"),
            .(ID_TRC, group, cohort, grid, borough, length_m)], by = "ID_TRC")
est[, `:=`(rel_time = fifelse(cohort == never, NA_real_, year - cohort),
           post = as.integer(cohort != never & year >= cohort))]
log_names <- paste0("log1p_", names(outcomes))
est[, (log_names) := lapply(.SD, log1p), .SDcols = names(outcomes)]
stopifnot(!anyNA(est[, ..log_names]), est[, .N, by = ID_TRC][, all(N == length(years))])

cat(sprintf("\nEstimation sample: %d segment-years, %d segments (%d treated, %d control), %d grid clusters\n",
            nrow(est), uniqueN(est$ID_TRC), uniqueN(est[group == "treated", ID_TRC]),
            uniqueN(est[group == "control", ID_TRC]), uniqueN(est$grid)))
cat("Treated segments by cohort (first exposure year):\n")
print(est[group == "treated", .(segments = uniqueN(ID_TRC)), by = cohort][order(cohort)])

# ---- Descriptives ------------------------------------------------------------

# Outcome distribution and covariate balance (guide, section 4.1): normalized
# differences (gap / pooled SD) in 2000-2003 levels and 2000-to-2003 changes of
# log(1 + permits), by permit type.
norm_diff <- function(x, g) {
  (mean(x[g == "treated"]) - mean(x[g == "control"])) /
    sqrt((var(x[g == "treated"]) + var(x[g == "control"])) / 2)
}
balance <- rbindlist(lapply(names(outcomes), function(y) {
  ly <- paste0("log1p_", y)
  seg_pre <- est[year <= 2003, .(level = mean(get(ly)),
                                 change = get(ly)[year == 2003] - get(ly)[year == 2000]),
                 by = .(ID_TRC, group)]
  data.table(
    outcome = y,
    share_zero = mean(est[[y]] == 0),
    treated_segments_any = est[group == "treated", any(get(y) > 0), by = ID_TRC][, sum(V1)],
    pre_mean_treated = est[group == "treated" & year < cohort, mean(get(y))],
    mean_control = est[group == "control", mean(get(y))],
    nd_level = norm_diff(seg_pre$level, seg_pre$group),
    nd_change = norm_diff(seg_pre$change, seg_pre$group)
  )
}))
cat("\nOutcomes and balance before 2004 (nd_ = normalized difference in log(1 + y)):\n")
print(balance, digits = 3)
cat(sprintf("Segment length: normalized difference %.3f\n",
            est[year == min(years), norm_diff(length_m, group)]))

trends <- melt(est, id.vars = c("year", "group", "cohort"), measure.vars = log_names,
               variable.name = "outcome")[
  , .(mean_log1p = mean(value)),
  by = .(year, outcome, series = fifelse(group == "control", paste0("Control (", ring_label, ")"),
                                         fifelse(cohort <= 2012, "Treated, cohorts 2004-2012",
                                                 "Treated, cohorts 2013-2017")))]
ggsave(file.path(diag_dir, paste0("01_raw_trends", suffix, ".pdf")),
       ggplot(trends, aes(year, mean_log1p, colour = series)) + geom_line() + geom_point(size = 0.8) +
         facet_wrap(~outcome, scales = "free_y") +
         labs(x = "Year", y = "Mean log(1 + permits) per segment", colour = NULL) +
         theme_minimal(base_size = 9) + theme(legend.position = "bottom"),
       width = 10, height = 6, device = "pdf")

# ---- Estimation --------------------------------------------------------------

# Event-time ATT_es(e) = sum_g w_{g,e} ATT(g, g + e), with w_{g,e} the cohort's
# share of treated segments observed at e (cohort-size weights, eq. 31). This is
# sunab's own aggregation; it is rebuilt here as a weight matrix W so that the
# aggregated covariance W V W' is available (vcov() returns the cohort-level one).
# Returns the event study over event_window with pointwise and sup-t bands, the
# simple average over att_window, and a joint test of the shown pre-periods.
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
  support <- used[group == "treated", .(segments = uniqueN(ID_TRC), cohorts = uniqueN(cohort)),
                  by = .(e = rel_time)]
  es <- data.table(e = e, att = b, se = se)[shown] |>
    _[, `:=`(lo = att - 1.96 * se, hi = att + 1.96 * se,
             lo_u = att - crit_sup * se, hi_u = att + crit_sup * se)] |>
    rbind(data.table(e = -1, att = 0, se = 0, lo = 0, hi = 0, lo_u = 0, hi_u = 0)) |>
    merge(support, by = "e", all.x = TRUE)
  setorder(es, e)

  # Summary ATT: simple average of ATT_es(e) over e in att_window (guide, Fig. 8).
  w <- as.numeric(e %in% att_window) / sum(e %in% att_window)
  pre <- which(e < -1 & shown)
  chi2 <- drop(t(b[pre]) %*% solve(V[pre, pre]) %*% b[pre])
  list(es = es, crit_sup = crit_sup, att_avg = sum(w * b),
       att_avg_se = sqrt(drop(t(w) %*% V %*% w)),
       pre_chi2 = chi2, pre_df = length(pre),
       pre_p = pchisq(chi2, length(pre), lower.tail = FALSE),
       # Restrictions on the cohort-level coefficients, for the wild bootstrap.
       R_avg = t(w) %*% W, R_pre = W[pre, , drop = FALSE])
}

# Wild cluster restricted (WCR) bootstrap p-value for H0: R beta = 0, with Webb
# six-point weights (few clusters; Cameron, Gelbach and Miller 2008; Webb 2023;
# MacKinnon, Nielsen and Webb 2023). Segment and year FE are partialled out
# once (FWL), so each draw is matrix algebra on cluster scores: under H0,
# y* = X b_r + v_g u_r, and the CRV Wald statistic of R b* is compared with the
# original one. Same formula as fwildclusterboot::boottest/mboottest, which do
# not parse sunab() models.
wild_boot <- function(model, R, B = n_boot) {
  data <- est[obs(model)]
  nm <- names(model$coefficients)
  stopifnot(identical(nm, colnames(R)) || ncol(R) == length(nm))
  e_k <- as.numeric(sub("^year::(-?[0-9]+):cohort::.*$", "\\1", nm))
  g_k <- as.numeric(sub("^.*:cohort::", "", nm))
  X <- vapply(seq_along(nm), function(k) as.numeric(data$cohort == g_k[k] & data$rel_time %in% e_k[k]),
              numeric(nrow(data)))
  dm <- demean(cbind(y = model.matrix(model, type = "lhs"), X), f = data[, .(ID_TRC, year)])
  y <- dm[, 1]; X <- dm[, -1, drop = FALSE]
  A <- solve(crossprod(X))
  b <- drop(A %*% crossprod(X, y))
  stopifnot(max(abs(b - model$coefficients)) < 1e-8)
  P <- R %*% A
  b_r <- b - drop(A %*% t(R) %*% solve(R %*% A %*% t(R), R %*% b))
  u <- y - drop(X %*% b)
  u_r <- y - drop(X %*% b_r)
  cl <- split(seq_len(nrow(data)), data$grid)
  # Per-cluster pieces in the q-dimensional restriction space.
  PS <- sapply(cl, function(i) P %*% crossprod(X[i, , drop = FALSE], u_r[i]))      # q x G
  PH <- lapply(cl, function(i) P %*% crossprod(X[i, , drop = FALSE]))               # q x k
  S <- sapply(cl, function(i) crossprod(X[i, , drop = FALSE], u_r[i]))              # k x G
  PS <- matrix(PS, nrow = nrow(R)); S <- matrix(S, nrow = ncol(X))
  wald <- function(num, Z) {  # num: q x B; Z: list over clusters of q x B scores
    q <- nrow(num); nb <- ncol(num)
    M <- array(0, c(q, q, nb))  # cluster-robust meat of R b, one q x q per draw
    for (i in seq_len(q)) for (j in i:q) {
      M[i, j, ] <- M[j, i, ] <- Reduce(`+`, lapply(Z, function(z) z[i, ] * z[j, ]))
    }
    if (q == 1) return(num[1, ]^2 / M[1, 1, ])
    vapply(seq_len(nb), function(b) drop(crossprod(num[, b], solve(M[, , b], num[, b]))), numeric(1))
  }
  s0 <- lapply(cl, function(i) P %*% crossprod(X[i, , drop = FALSE], u[i]))
  W0 <- wald(R %*% b, s0)
  v <- matrix(sample(c(-sqrt(1.5), -1, -sqrt(0.5), sqrt(0.5), 1, sqrt(1.5)),
                     length(cl) * B, replace = TRUE), nrow = length(cl))           # G x B
  num <- PS %*% v                                                                    # R b* (R b_r = 0)
  delta <- A %*% (S %*% v)                                                           # b* - b_r
  Z <- lapply(seq_along(cl), function(g) {
    PS[, g, drop = FALSE] %*% v[g, , drop = FALSE] - PH[[g]] %*% delta
  })
  Wb <- wald(num, Z)
  mean(Wb >= W0)
}

fits <- lapply(setNames(names(outcomes), names(outcomes)), function(y) {
  ly <- paste0("log1p_", y)
  m_log <- feols(as.formula(paste(ly, "~ sunab(cohort, year) | ID_TRC + year")),
                 data = est, cluster = ~grid)
  m_twfe <- feols(as.formula(paste(ly, "~ post | ID_TRC + year")), data = est, cluster = ~grid)
  m_pois <- if (y %in% pois_outcomes) {
    fepois(as.formula(paste(y, "~ sunab(cohort, year) | ID_TRC + year")), data = est, cluster = ~grid)
  }
  es <- event_study(m_log)
  es$boot_p_avg <- wild_boot(m_log, es$R_avg)
  es$boot_p_pre <- wild_boot(m_log, es$R_pre)
  list(m_log = m_log, m_twfe = m_twfe, m_pois = m_pois, es = es,
       es_pois = if (!is.null(m_pois)) event_study(m_pois))
})

summary_tab <- rbindlist(lapply(names(outcomes), function(y) {
  f <- fits[[y]]
  data.table(
    outcome = y,
    att_log1p = f$es$att_avg, se_log1p = f$es$att_avg_se, p_avg_boot = f$es$boot_p_avg,
    pretrend_p_log1p = f$es$pre_p, pretrend_p_boot = f$es$boot_p_pre,
    att_pois = f$es_pois$att_avg %||% NA_real_, se_pois = f$es_pois$att_avg_se %||% NA_real_,
    pretrend_p_pois = f$es_pois$pre_p %||% NA_real_,
    twfe_log1p = coef(f$m_twfe)[["post"]], twfe_se = se(f$m_twfe)[["post"]],
    treated_segments_any = balance[outcome == y, treated_segments_any]
  )
}))

for (y in names(outcomes)) {
  r <- fits[[y]]$es
  cat(sprintf("\n==== %s: log(1 + %s) ====\nsup-t critical value over e in [%d, %d]: %.2f\n",
              outcomes[[y]], y, event_window[1], event_window[2], r$crit_sup))
  print(r$es[, .(e, att, se, lo, hi, lo_u, hi_u, segments, cohorts)], digits = 3)
  cat(sprintf("Average over e = %d..%d: %.4f (SE %.4f), 95%% CI [%.4f, %.4f]\n",
              min(att_window), max(att_window), r$att_avg, r$att_avg_se,
              r$att_avg - 1.96 * r$att_avg_se, r$att_avg + 1.96 * r$att_avg_se))
  cat(sprintf("Joint Wald test of pre-periods e in [%d, -2]: chi2(%d) = %.2f, p = %.3f\n",
              event_window[1], r$pre_df, r$pre_chi2, r$pre_p))
  cat(sprintf("Wild cluster bootstrap (WCR, Webb, B = %d): average ATT p = %.4f; pre-trend p = %.4f\n",
              n_boot, r$boot_p_avg, r$boot_p_pre))
}
cat(sprintf(paste0("\nSummary, average ATT over e = %d..%d. log1p: log(1 + y) with OLS; ",
                   "pois: Poisson PML in log points (proportional); twfe: static TWFE on log(1 + y), ",
                   "comparison only (guide, section 5.3).\n"), min(att_window), max(att_window)))
print(summary_tab, digits = 3)

# ---- Figure ------------------------------------------------------------------

ink <- "#3a3a38"
n_treated <- uniqueN(est[group == "treated", ID_TRC])
n_control <- uniqueN(est[group == "control", ID_TRC])
panel_levels <- unname(outcomes)

plot_es <- rbindlist(lapply(names(outcomes), function(y) {
  fits[[y]]$es$es[, .(e, att, lo, hi, lo_u, hi_u, outcome = outcomes[[y]])]
}))
plot_es[, outcome := factor(outcome, levels = panel_levels)]
labels <- summary_tab[, .(
  outcome = factor(outcomes[outcome], levels = panel_levels),
  text = sprintf("Average ATT, years 0-%d: %.3f (SE %.3f)\nWild bootstrap p: ATT %.3f, pre-trends %.3f\nZero in %.0f%% of segment-years",
                 max(att_window), att_log1p, se_log1p, p_avg_boot, pretrend_p_boot,
                 100 * balance$share_zero[match(outcome, balance$outcome)])
)]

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
    title = sprintf("Effect of a nearby %s pedestrianization on building permits, by permit type", treatment),
    x = sprintf("Years since the first %s pedestrianization within %g m", treatment, inner_radius),
    y = "ATT on log(1 + permits per segment-year)",
    caption = paste0(
      "Sun-Abraham event studies (Callaway-Sant'Anna equivalent with a never-treated comparison group), ",
      "segment and year fixed effects, base year -1 (hollow point).\n",
      "Treated: ", n_treated, " segments within ", format(inner_radius), " m of a ", treatment, " pedestrianized segment, ",
      "first exposed ", min(est$cohort), "-", max(est$cohort[est$cohort != never]),
      if (treatment == "seasonal") sprintf(" (not within %g m of a permanent one)", inner_radius) else "",
      ". Comparison: ", n_control, " segments ", ring_label,
      " from every ", treatment, " pedestrianized segment.\n",
      "Dark bars: pointwise 95% CI; light bars: sup-t uniform 95% band. SEs clustered by 1 km grid cell (",
      uniqueN(est$grid), " clusters, ", uniqueN(est[group == "treated", grid]),
      " with treated segments; p-values from a wild cluster restricted bootstrap with Webb weights, B = ", n_boot, ").\n",
      "Segments with permit coverage in every year 2000-2017. ",
      "Source: Ville de Montréal, permis de construction; 2017 pedestrian-street catalog."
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

# ---- Save --------------------------------------------------------------------

saveRDS(list(fits = fits, summary = summary_tab, balance = balance, sample = est),
        file.path(out_dir, paste0("01_did_ring_permits", suffix, ".rds")))
message("Saved ", fig_path)
