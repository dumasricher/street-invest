# Address-level matched event study of renovation permits around
# pedestrianized streets (Sun-Abraham on a propensity-score matched sample).
#
# Design:
# - Units are the City's address points (data/clean_address_panel.R), 2000-2017,
#   with permits covered from 2000 (the address's segment observed every year).
# - Outcome: 1 if the address has at least one transformation (renovation)
#   permit in the year (linear probability).
# - Treated: addresses within 50 m of a permanent pedestrianized segment. The
#   cohort G is the first year any permanent pedestrianized segment within
#   50 m is pedestrianized, 2004-2017; addresses near an undated or pre-2000
#   project are dropped.
#   With the argument `seasonal`, treatment is instead a seasonal (temporary,
#   summer) pedestrianized segment within 50 m, the cohort is its first
#   closure year (seasonal_year), and addresses also within 50 m of a
#   permanent segment are dropped so the two treatments do not mix.
# - Optional second argument `residential` or `business`: restrict treated and
#   candidate controls to addresses of that building_use (from permits issued
#   before 2004, see data/README.md) before matching.
# - Candidate controls: addresses with no pedestrianized segment of either
#   type within 200 m (no further spillover buffer). Boroughs with treated
#   addresses only.
# - Covariates: those of the address's street segment (log metro distance,
#   intersection density, 2006 census, road group), the address's renovation
#   permit indicator in each year 2000-2003 and its number of 2000-2003 years
#   with any permit, and the borough.
# - Road group: the segment's geobase class collapsed to local, collector and
#   artery (secondary, principal, highway). Class is the current one, and some
#   pedestrianized segments were reclassified as pedestrian ways after
#   treatment, so pedestrian ways (and the other minor classes) count as local.
# - Matching: 3:1 nearest neighbour without replacement, exact on borough,
#   road group, the four yearly renovation indicators and the any-permit
#   count; within those cells, Mahalanobis distance on the six continuous
#   segment covariates, among controls within 0.2 SD of the treated address's
#   logit propensity score (logit on all covariates).
# - Estimation as in 03_matched_did_sites.R: fixest::sunab with never-treated
#   matched controls, address and year FE, matching weights, cohort-size
#   aggregation to event time, pointwise and sup-t bands. SEs and wild cluster
#   restricted bootstrap p-values (Webb weights) by 1 km grid cell.
#   Robustness: the same without addresses whose first 2000-2017 permit is
#   new construction (addresses that may not have existed in 2000).
# - Optional third argument `cnn` (default `ps`): match instead on the
#   location score of the address's segment, from the CNN of
#   analysis/06_location_score_cnn.R (out-of-fold, pre-treatment maps).
#   Permanent treatment only: the seasonal CNN was dropped.
#   3:1 nearest neighbour on the logit of the location score, without
#   replacement, with the same exact matches, a 0.2 SD caliper on that logit,
#   and no Mahalanobis step. The run also reports the held-out AUC of the
#   location score and of the logit propensity score (refit out of fold on
#   the CNN's grid-cluster folds) for treated vs candidate-control addresses,
#   and how much the matched sample changes with the second-seed scores.
#   analysis/07_compare_matching.R then compares the two matchings.
#
# Run from the repository root, after data/clean_address_panel.R:
#   Rscript analysis/04_matched_es_addresses.R            # permanent
#   Rscript analysis/04_matched_es_addresses.R seasonal   # seasonal
#   Rscript analysis/04_matched_es_addresses.R permanent business   # subsample
#   Rscript analysis/04_matched_es_addresses.R permanent all cnn    # location score
#
# Inputs:  data/processed/address_points.gpkg,
#          data/processed/address_permit_counts.csv,
#          data/processed/montreal_street_segments.gpkg,
#          analysis/output/location_scores[_seed2].csv (cnn mode)
# Outputs: figures/es_addresses_renovation[_seasonal][_use][_cnn].pdf,
#          analysis/output/04_matched_es_addresses[_seasonal][_use][_cnn].rds,
#          analysis/output/diagnostics/04_pscore_addresses[_seasonal][_use].pdf (ps) or
#          04_location_score_addresses[_use]_cnn.pdf (cnn)

suppressPackageStartupMessages({
  library(sf)
  library(data.table)
  library(MatchIt)
  library(fixest)
  library(ggplot2)
})

set.seed(20261126)  # matching ties, sup-t draws and bootstrap weights

# ---- Settings ----------------------------------------------------------------

args <- commandArgs(TRUE)
treatment <- if (length(args) >= 1) args[1] else "permanent"
use_sample <- if (length(args) >= 2) args[2] else "all"
matching <- if (length(args) >= 3) args[3] else "ps"
stopifnot(treatment %in% c("permanent", "seasonal"), use_sample %in% c("all", "residential", "business"),
          matching %in% c("ps", "cnn"))
if (matching == "cnn" && treatment != "permanent") {
  stop("cnn matching is available for permanent treatment only (the seasonal CNN was dropped)")
}
suffix <- paste0(if (treatment == "seasonal") "_seasonal" else "",
                 if (use_sample != "all") paste0("_", use_sample) else "",
                 if (matching == "cnn") "_cnn" else "")

points_path   <- file.path("data", "processed", "address_points.gpkg")
counts_path   <- file.path("data", "processed", "address_permit_counts.csv")
segments_path <- file.path("data", "processed", "montreal_street_segments.gpkg")
score_path    <- file.path("analysis", "output", "location_scores.csv")
score2_path   <- file.path("analysis", "output", "location_scores_seed2.csv")
out_dir       <- file.path("analysis", "output")
diag_dir      <- file.path(out_dir, "diagnostics")
fig_path      <- file.path("figures", paste0("es_addresses_renovation", suffix, ".pdf"))
years         <- 2000:2017
pre_years     <- 2000:2003
treat_radius  <- 50     # treated: within this distance of a treated segment, metres
control_clear <- 200    # controls: no pedestrianized segment within this, metres
match_ratio   <- 3
caliper_sd    <- 0.2    # in SD of the matching score's logit (propensity or location score)
grid_size     <- 1000   # cluster cells, metres
never         <- 10000  # sunab code for never-treated
event_window  <- c(-6, 8)
att_window    <- 0:5
n_sim         <- 1e5
n_boot        <- 9999
covariates <- c(
  log_dist_metro  = "Log distance to metro (m)",
  intersections   = "Intersections per km2 (500 m)",
  log_pop_density = "Log population density, 2006",
  log_income      = "Log median household income, 2006",
  renter_share    = "Renter share, 2006",
  carfree_share   = "Car-free commute share, 2006",
  reno_2000       = "Renovation permit in 2000",
  reno_2001       = "Renovation permit in 2001",
  reno_2002       = "Renovation permit in 2002",
  reno_2003       = "Renovation permit in 2003",
  pre_any         = "Years 2000-2003 with any permit"
)
mahal_vars <- names(covariates)[1:6]  # continuous segment covariates
exact_vars <- c("borough", "road_group", paste0("reno_", pre_years), "pre_any")
road_groups <- c(local = "local", `pedestrian way` = "local", private = "local",
                 `business place` = "local", quay = "local", planned = "local",
                 collector = "collector", `secondary artery` = "artery",
                 `principal artery` = "artery", highway = "artery")
dir.create(diag_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Addresses ---------------------------------------------------------------

pts <- st_read(points_path, layer = "address_points", quiet = TRUE)
segments <- st_read(segments_path, layer = "segments", quiet = TRUE)
counts <- fread(counts_path, select = c("ID_ADRESSE", "year", "permits_transformation", "permits_total"))

if (treatment == "permanent") {
  perm <- segments[segments$ever_treated == 1, ]
  perm$start <- perm$treatment_year
  dist_treat <- pts$dist_to_treated_m
  mixed <- rep(FALSE, nrow(pts))
} else {
  perm <- segments[segments$seasonal_segment == 1, ]
  perm$start <- perm$seasonal_year
  dist_treat <- pts$dist_to_seasonal_m
  mixed <- pts$dist_to_treated_m <= treat_radius  # also near a permanent segment
}
near <- which(dist_treat <= treat_radius + 1)  # +1: distances are rounded
w <- st_is_within_distance(pts[near, ], perm, dist = treat_radius)
first_year <- rep(NA_real_, nrow(pts))
first_year[near] <- vapply(w, function(j) {
  y <- perm$start[j]
  if (length(y) == 0 || anyNA(y)) NA_real_ else min(y)
}, numeric(1))
n_near_perm <- integer(nrow(pts)); n_near_perm[near] <- lengths(w)

xy <- st_coordinates(pts)
seg <- st_drop_geometry(segments)[match(pts$ID_TRC, segments$ID_TRC), ]
addr <- data.table(
  ID_ADRESSE = pts$ID_ADRESSE,
  ID_TRC = pts$ID_TRC,
  borough = pts$borough,
  grid = paste(floor(xy[, 1] / grid_size), floor(xy[, 2] / grid_size), sep = "_"),
  first_year = first_year,
  new_build = !is.na(pts$first_construction_year) & pts$first_construction_year == pts$first_permit_year,
  permit_start_year = pts$permit_start_year,
  building_use = pts$building_use,
  log_dist_metro = log(seg$dist_metro_m),
  intersections = seg$intersections_per_km2,
  log_pop_density = log(seg$pop_density_2006),
  log_income = log(seg$median_hh_income_2006),
  renter_share = seg$renter_share_2006,
  carfree_share = seg$carfree_commute_share_2006,
  road_group = unname(road_groups[seg$road_class])
)
addr[, group := fcase(
  n_near_perm > 0 & !mixed & !is.na(first_year) & first_year >= 2004 & first_year <= max(years), "treated",
  n_near_perm == 0 & pts$dist_to_treated_m > control_clear & pts$dist_to_seasonal_m > control_clear, "control",
  default = "dropped"
)]
cat("Addresses by group:\n")
print(addr[, .N, by = group])
addr <- addr[group != "dropped" & !is.na(permit_start_year) & permit_start_year <= min(years)]
if (use_sample != "all") {
  cat("\nBuilding use (permits before 2004) by group:\n")
  print(dcast(addr[, .N, by = .(building_use, group)], building_use ~ group, value.var = "N"))
  addr <- addr[building_use %in% use_sample]
}

pre <- counts[year %in% pre_years]
pre <- CJ(ID_ADRESSE = addr$ID_ADRESSE, year = pre_years)[
  pre[, .(ID_ADRESSE, year, reno = as.integer(permits_transformation > 0), any = as.integer(permits_total > 0))],
  on = .(ID_ADRESSE, year), `:=`(reno = i.reno, any = i.any)]
pre[is.na(reno), `:=`(reno = 0L, any = 0L)]
pre <- dcast(pre, ID_ADRESSE ~ paste0("reno_", year), value.var = "reno")[
  pre[, .(pre_any = sum(any)), by = ID_ADRESSE], on = "ID_ADRESSE"]
addr <- pre[addr, on = "ID_ADRESSE"]
n_cov <- addr[, .(covered = .N), by = group]
addr <- addr[complete.cases(addr[, c(names(covariates), "road_group"), with = FALSE])]
cat("\nAddresses covered from 2000, then also with complete covariates:\n")
print(merge(n_cov, addr[, .(complete = .N), by = group], by = "group"))

treated_boroughs <- addr[group == "treated", unique(borough)]
cat("\nTreated addresses by borough:\n")
print(addr[group == "treated", .N, by = borough][order(-N)])
addr <- addr[borough %in% treated_boroughs]
addr[, `:=`(treat = as.integer(group == "treated"), borough = factor(borough),
            road_group = factor(road_group, c("local", "collector", "artery")))]
cat("\nRoad group by treatment:\n")
print(addr[, table(road_group, treat)])
cat(sprintf("Candidate sample: %d treated, %d controls, %d boroughs\n",
            addr[treat == 1, .N], addr[treat == 0, .N], nlevels(addr$borough)))

# ---- Location score (cnn mode) -----------------------------------------------

# Each address takes its segment's out-of-fold location score and fold.
read_scores <- function(path) {
  sc <- fread(path, colClasses = c(ID_TRC = "character"))[treatment_type == treatment]
  stopifnot(!anyDuplicated(sc$ID_TRC))
  sc[, .(ID_TRC, location_score, fold)]
}
logit_clamped <- function(p) qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6))
if (matching == "cnn") {
  stopifnot(file.exists(score_path))
  addr <- read_scores(score_path)[addr, on = "ID_TRC"]
  if (anyNA(addr$location_score)) {
    stop(addr[is.na(location_score), .N], " candidate addresses have no location score; rerun analysis/06_location_score_cnn.R")
  }
  addr[, logit_location_score := logit_clamped(location_score)]
}

# ---- Matching ----------------------------------------------------------------

match_formula <- reformulate(c(names(covariates), "road_group", "borough"), response = "treat")
match_on_location_score <- function(logit_score) {
  matchit(match_formula, data = as.data.frame(addr), method = "nearest", distance = logit_score,
          ratio = match_ratio, replace = FALSE, caliper = caliper_sd, std.caliper = TRUE,
          exact = reformulate(exact_vars))
}
if (matching == "ps") {
  m <- matchit(match_formula,
               data = as.data.frame(addr), method = "nearest", distance = "glm",
               link = "linear.logit", ratio = match_ratio, replace = FALSE,
               caliper = caliper_sd, std.caliper = TRUE,
               exact = reformulate(exact_vars), mahvars = reformulate(mahal_vars))
} else {
  m <- match_on_location_score(addr$logit_location_score)
}
score_col <- if (matching == "ps") "logit_ps" else "logit_location_score"
score_label <- if (matching == "ps") "Propensity score (logit)" else "Location score (logit)"
print(m)
bal <- summary(m, un = TRUE, standardize = TRUE)
bal_rows <- c("distance", names(covariates), paste0("road_group", c("local", "collector", "artery")))
smd <- data.table(
  variable = bal_rows,
  label = c(score_label, unname(covariates), paste("Road group:", c("local", "collector", "artery"))),
  smd_before = bal$sum.all[bal_rows, "Std. Mean Diff."],
  smd_after = bal$sum.matched[bal_rows, "Std. Mean Diff."],
  var_ratio_after = bal$sum.matched[bal_rows, "Var. Ratio"]
)
cat("\nBalance: standardized mean differences before and after matching\n")
print(smd, digits = 3)
print(bal$nn)

addr[, (score_col) := m$distance]
addr[, weight := m$weights]
cat(sprintf("\nMatched: %d treated, %d controls; %d treated unmatched (no control in their exact cell within the caliper)\n",
            addr[weight > 0 & treat == 1, .N], addr[weight > 0 & treat == 0, .N],
            addr[treat == 1 & weight == 0, .N]))
cat(sprintf("Max abs SMD after matching (excluding the score): %.3f\n", max(abs(smd$smd_after[-1]))))

# Held-out AUC for treated vs candidate-control addresses, on the CNN's
# grid-cluster folds: the location score is already out of fold; the logit
# propensity score (same specification as the ps matching) is refit on the
# other four folds. Columns of a borough absent from the training folds get 0.
auc <- function(score, y) {
  rk <- rank(score)
  (sum(rk[y == 1]) - sum(y == 1) * (sum(y == 1) + 1) / 2) / (sum(y == 1) * sum(y == 0))
}
auc_tab <- NULL; seed2 <- NULL
if (matching == "cnn") {
  X_ps <- model.matrix(match_formula, addr)
  oof_ps <- numeric(nrow(addr))
  for (k in sort(unique(addr$fold))) {
    tr <- addr$fold != k
    keep <- colSums(abs(X_ps[tr, , drop = FALSE])) > 0
    fit <- suppressWarnings(glm.fit(X_ps[tr, keep, drop = FALSE], addr$treat[tr], family = binomial()))
    b <- fit$coefficients; b[is.na(b)] <- 0
    oof_ps[!tr] <- drop(X_ps[!tr, keep, drop = FALSE] %*% b)
  }
  auc_tab <- data.table(
    score = c("Location score", "Propensity score (logit)"),
    auc_heldout = c(auc(addr$logit_location_score, addr$treat), auc(oof_ps, addr$treat)))
  addr[, logit_ps_oof := oof_ps]
  cat(sprintf("\nHeld-out AUC, treated vs candidate controls (%d folds of 1 km grid cells):\n",
              uniqueN(addr$fold)))
  print(auc_tab, digits = 3)

  # Second-seed location scores: how much does the matched sample move?
  if (file.exists(score2_path)) {
    sc2 <- read_scores(score2_path)
    ls2 <- logit_clamped(sc2$location_score[match(addr$ID_TRC, sc2$ID_TRC)])
    stopifnot(!anyNA(ls2))
    m2 <- match_on_location_score(ls2)
    c1 <- addr$ID_ADRESSE[addr$treat == 0 & m$weights > 0]
    c2 <- addr$ID_ADRESSE[addr$treat == 0 & m2$weights > 0]
    seed2 <- data.table(
      cor_logit_score = cor(addr$logit_location_score, ls2),
      treated_matched_seed1 = sum(addr$treat == 1 & m$weights > 0),
      treated_matched_seed2 = sum(addr$treat == 1 & m2$weights > 0),
      controls_seed1 = length(c1), controls_seed2 = length(c2),
      controls_shared = length(intersect(c1, c2)),
      controls_jaccard = length(intersect(c1, c2)) / length(union(c1, c2)))
    cat("\nSecond-seed location scores: correlation and matched-control overlap with the main seed\n")
    print(seed2, digits = 3)
  }
}

score_plot <- rbind(addr[, .(score = get(score_col), weight = 1, group, stage = "Before matching")],
                    addr[weight > 0, .(score = get(score_col), weight, group, stage = "After matching")])
score_plot[, `:=`(stage = factor(stage, c("Before matching", "After matching")),
               weight = weight / sum(weight)), by = .(stage, group)]
score_file <- if (matching == "ps") "04_pscore_addresses" else "04_location_score_addresses"
ggsave(file.path(diag_dir, paste0(score_file, suffix, ".pdf")),
       ggplot(score_plot, aes(score, weight = weight, colour = group, fill = group)) +
         geom_density(alpha = 0.25) + facet_wrap(~stage, scales = "free_y") +
         scale_colour_manual(values = c(treated = "#0d366b", control = "#86b6ef")) +
         scale_fill_manual(values = c(treated = "#0d366b", control = "#86b6ef")) +
         labs(x = if (matching == "ps") "Logit propensity score" else "Logit location score",
              y = "Density", colour = NULL, fill = NULL) +
         theme_minimal(base_size = 9) + theme(legend.position = "top"),
       width = 8, height = 4, device = "pdf")

# ---- Panel -------------------------------------------------------------------

panel <- CJ(ID_ADRESSE = addr[weight > 0, ID_ADRESSE], year = years)  # matched addresses
panel <- counts[, .(ID_ADRESSE, year, reno = as.integer(permits_transformation > 0))][
  panel, on = .(ID_ADRESSE, year)]
panel[is.na(reno), reno := 0L]
panel <- addr[, c("ID_ADRESSE", "group", "treat", "grid", "borough", "weight", "new_build",
                  "first_year", names(covariates)), with = FALSE][panel, on = "ID_ADRESSE"]
panel[, cohort := fifelse(treat == 1, first_year, never)]
panel[, rel_time := fifelse(cohort == never, NA_real_, year - cohort)]
stopifnot(!anyNA(panel$reno), panel[, .N, by = ID_ADRESSE][, all(N == length(years))])

est <- panel[weight > 0]
cat(sprintf("\nMatched panel: %d address-years, %d addresses (%d treated, %d control), %d grid clusters (%d with treated addresses)\n",
            nrow(est), uniqueN(est$ID_ADRESSE), uniqueN(est[treat == 1, ID_ADRESSE]),
            uniqueN(est[treat == 0, ID_ADRESSE]), uniqueN(est$grid), uniqueN(est[treat == 1, grid])))
cat("Treated addresses by cohort (matched):\n")
print(est[treat == 1 & year == min(years), .N, by = cohort][order(cohort)])
cat("\nShare of address-years with a renovation permit, 2000-2003 and 2004-2017:\n")
print(est[, .(pre = mean(reno[year %in% pre_years]), post = mean(reno[!year %in% pre_years])),
          by = group], digits = 3)

# ---- Event study -------------------------------------------------------------

event_study <- function(model, data) {
  b_gt <- coef(summary(model, agg = FALSE))
  V_gt <- vcov(model)
  stopifnot(identical(names(b_gt), colnames(V_gt)))
  gt <- data.table(e = as.numeric(sub("^year::(-?[0-9]+):cohort::.*$", "\\1", names(b_gt))),
                   g = as.numeric(sub("^.*:cohort::", "", names(b_gt))))
  used <- data[obs(model)]
  gt <- used[treat == 1, .(n = .N), by = .(g = cohort, e = rel_time)][gt, on = .(g, e)]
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

# WCR bootstrap as in 03, for weighted least squares: FE are partialled out
# with the matching weights, then rows are scaled by sqrt(weight).
wild_boot <- function(model, R, data, B = n_boot) {
  data <- data[obs(model)]
  nm <- names(model$coefficients)
  e_k <- as.numeric(sub("^year::(-?[0-9]+):cohort::.*$", "\\1", nm))
  g_k <- as.numeric(sub("^.*:cohort::", "", nm))
  X <- vapply(seq_along(nm), function(k) as.numeric(data$cohort == g_k[k] & data$rel_time %in% e_k[k]),
              numeric(nrow(data)))
  dm <- demean(cbind(y = model.matrix(model, type = "lhs"), X), f = data[, .(ID_ADRESSE, year)],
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

fit_sa <- function(data) {
  model <- feols(reno ~ sunab(cohort, year) | ID_ADRESSE + year, data = data,
                 weights = ~weight, cluster = ~grid)
  es <- event_study(model, data)
  es$boot_p_avg <- wild_boot(model, es$R_avg, data)
  es$boot_p_pre <- wild_boot(model, es$R_pre, data)
  list(model = model, es = es)
}
sa <- fit_sa(est)
sa_no_new <- fit_sa(est[new_build == FALSE])

# ---- Results -----------------------------------------------------------------

summary_tab <- rbindlist(lapply(list(main = sa, no_new_build = sa_no_new), function(f) data.table(
  att = f$es$att_avg, se = f$es$att_avg_se, p_att_boot = f$es$boot_p_avg,
  pretrend_p = f$es$pre_p, pretrend_p_boot = f$es$boot_p_pre)), idcol = "sample")
summary_tab[, treated := c(uniqueN(est[treat == 1, ID_ADRESSE]),
                           uniqueN(est[treat == 1 & new_build == FALSE, ID_ADRESSE]))]
cat(sprintf("\nsup-t critical value: %.2f\n", sa$es$crit_sup))
print(sa$es$es, digits = 3)
base_rate <- est[treat == 1 & year %in% pre_years, mean(reno)]
cat(sprintf("\nAverage ATT on P(renovation permit) over e = %d..%d (treated 2000-2003 mean %.3f):\n",
            min(att_window), max(att_window), base_rate))
print(summary_tab, digits = 3)

# ---- Figure ------------------------------------------------------------------

ink <- "#3a3a38"
plot_es <- sa$es$es
label <- sprintf("Average ATT, years 0-%d: %.4f (SE %.4f)\nWild bootstrap p: ATT %.3f, pre-trends %.3f\nTreated 2000-2003 mean: %.3f",
                 max(att_window), sa$es$att_avg, sa$es$att_avg_se, sa$es$boot_p_avg, sa$es$boot_p_pre, base_rate)
n_treated <- uniqueN(est[treat == 1, ID_ADRESSE])
n_control <- uniqueN(est[treat == 0, ID_ADRESSE])

fig <- ggplot(plot_es, aes(e, att)) +
  geom_hline(yintercept = 0, colour = "#9a9a96", linewidth = 0.3) +
  geom_vline(xintercept = -0.5, colour = "#9a9a96", linewidth = 0.3, linetype = "22") +
  geom_errorbar(aes(ymin = lo_u, ymax = hi_u), width = 0, colour = "#86b6ef", linewidth = 0.5) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, colour = "#0d366b", linewidth = 1) +
  geom_point(aes(shape = e == -1), colour = "#0d366b", fill = "white", size = 1.6) +
  annotate("text", x = event_window[1] - 0.3, y = Inf, label = label,
           hjust = 0, vjust = 1.15, size = 2.4, colour = ink, lineheight = 1.05) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21), guide = "none") +
  scale_x_continuous(breaks = seq(event_window[1], event_window[2], 2)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
  labs(
    title = sprintf("Renovation permits at %saddresses within %g m of %s pedestrianized streets",
                    if (use_sample == "all") "" else paste(use_sample, ""), treat_radius, treatment),
    x = sprintf("Years since the first %s pedestrianization within %g m", treatment, treat_radius),
    y = "ATT on P(renovation permit in the year)",
    caption = paste0(
      "Sun-Abraham event study on a ", if (matching == "ps") "propensity-score" else "location-score",
      " matched sample (never-treated matched controls), address and year ",
      "fixed effects, matching weights, base year -1 (hollow point).\n",
      "Treated: ", n_treated, " addresses within ", treat_radius, " m of a ", treatment, " pedestrianized segment",
      if (treatment == "seasonal") paste0(" (none within ", treat_radius, " m of a permanent one; cohort = first summer closure)") else "",
      ", cohorts ",
      min(est$cohort), "-", max(est$cohort[est$cohort != never]), ".\nControls: ", n_control,
      " addresses with no pedestrianized segment within ", control_clear, " m, matched ", match_ratio,
      ":1 without replacement, exact on borough, road group (local, collector, artery),\n",
      "renovation permit in each year 2000-2003 and the number of 2000-2003 years with any permit; ",
      if (matching == "ps") paste0(
        "\nthen Mahalanobis distance on the segment's metro distance, intersection density\n",
        "and 2006 census density, income, renter and car-free commute shares, within ", caliper_sd,
        " SD of the logit propensity score (all covariates and borough).\n")
      else paste0(
        "then nearest neighbour\non the logit location score of the address's segment (out-of-fold CNN on ",
        "pre-treatment maps), within ", caliper_sd, " SD of it.\n"),
      "Dark bars: pointwise 95% CI; light bars: sup-t uniform 95% band. SEs clustered by 1 km grid cell (",
      uniqueN(est$grid), " clusters, ", uniqueN(est[treat == 1, grid]), " with treated addresses); p-values from a wild ",
      "cluster restricted bootstrap with Webb weights, B = ", n_boot, ".\n",
      if (use_sample != "all") paste0("Sample: ", use_sample, " addresses, classified from the building type of their permits issued before 2004.\n") else "",
      "Addresses with permit coverage 2000-2017. Source: Ville de Montréal, adresses ponctuelles, permis de construction, ",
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
ggsave(fig_path, fig, width = 11, height = 6, device = "pdf")

saveRDS(list(matchit = m, balance = smd, sa = sa, sa_no_new_build = sa_no_new,
             summary = summary_tab,
             sample = addr, matching = matching, auc = auc_tab, seed2 = seed2),
        file.path(out_dir, paste0("04_matched_es_addresses", suffix, ".rds")))
message("Saved ", fig_path)
