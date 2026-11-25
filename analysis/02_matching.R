# Propensity-score matching of treated and control street segments.
#
# Treated units follow analysis/01_did_ring_permits.R: segments within 200 m
# of a permanent pedestrianized segment, first exposed 2004-2017. Candidate
# controls are every other segment with no pedestrianized segment of either
# type within 200 m (no distance buffer: spillovers are not handled here).
# The propensity score is a logit on pre-treatment segment covariates (metro
# distance, intersection density, 2006 census, 2000-2003 permits) with borough
# fixed effects, which absorb local politics and other borough-level factors.
# Matching is 1:3 nearest neighbour on the score, without replacement, within
# a caliper of 0.2 SD of the logit score (Austin 2011).
#
# Run from the repository root, after data/clean_montreal_street_panel.R:
#   Rscript analysis/02_matching.R
#
# Inputs:  data/processed/montreal_street_segment_panel.csv
#          data/processed/montreal_street_segments.gpkg
# Outputs: figures/pscore_density.pdf, analysis/output/02_matching.rds

suppressPackageStartupMessages({
  library(sf)
  library(data.table)
  library(MatchIt)
  library(ggplot2)
})

set.seed(20261125)  # MatchIt breaks ties in nearest-neighbour matching at random

# ---- Settings ----------------------------------------------------------------

panel_path    <- file.path("data", "processed", "montreal_street_segment_panel.csv")
segments_path <- file.path("data", "processed", "montreal_street_segments.gpkg")
out_dir       <- file.path("analysis", "output")
fig_path      <- file.path("figures", "pscore_density.pdf")
years         <- 2000:2017
pre_years     <- 2000:2003  # before the first cohort (2004)
inner_radius  <- 200        # treated: within this distance of a permanent segment, metres
match_ratio   <- 3          # controls per treated segment
caliper_sd    <- 0.2        # caliper, in SD of the logit propensity score
covariates <- c(
  log_dist_metro      = "Log distance to metro (m)",
  intersections       = "Intersections per km2 (500 m)",
  log_pop_density     = "Log population density, 2006",
  log_income          = "Log median household income, 2006",
  renter_share        = "Renter share, 2006",
  carfree_share       = "Car-free commute share, 2006",
  pre_log1p_permits   = "Mean log(1 + permits), 2000-2003"
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Data and sample ---------------------------------------------------------

segments <- st_read(segments_path, layer = "segments", quiet = TRUE)
panel <- fread(panel_path, colClasses = c(ID_TRC = "character"),
               select = c("ID_TRC", "year", "permits_total", "permits_observed"))

# Exposure to permanent (and, for controls, seasonal) pedestrianized segments.
perm <- segments[segments$ever_treated == 1, ]
near_perm <- st_is_within_distance(segments, perm, dist = inner_radius)
near_seas <- lengths(st_is_within_distance(segments, segments[segments$seasonal_segment == 1, ],
                                           dist = inner_radius)) > 0
first_year <- vapply(near_perm, function(j) {
  y <- perm$treatment_year[j]
  if (length(y) == 0 || anyNA(y)) NA_real_ else min(y)  # NA if any nearby project is undated
}, numeric(1))

seg <- data.table(
  ID_TRC = segments$ID_TRC,
  borough = segments$ARR_GCH,
  n_near_perm = lengths(near_perm),
  near_seas = near_seas,
  first_year = first_year,
  segments[, c("dist_metro_m", "intersections_per_km2", "pop_density_2006",
               "median_hh_income_2006", "renter_share_2006",
               "carfree_commute_share_2006")] |> st_drop_geometry()
)
seg[, group := fcase(
  n_near_perm > 0 & !is.na(first_year) & first_year >= min(years) & first_year <= max(years), "treated",
  n_near_perm == 0 & !near_seas, "control",
  default = "dropped"
)]

# Same coverage rule as 01: permits observed in every year 2000-2017.
always_observed <- panel[year %in% years,
                         .(full = sum(permits_observed == 1) == length(years)),
                         by = ID_TRC][full == TRUE, ID_TRC]
pre_permits <- panel[year %in% pre_years & ID_TRC %in% always_observed,
                     .(pre_log1p_permits = mean(log1p(permits_total))), by = ID_TRC]

dat <- seg[group != "dropped" & ID_TRC %in% always_observed][pre_permits, on = "ID_TRC", nomatch = NULL]
dat[, `:=`(
  treat = as.integer(group == "treated"),
  log_dist_metro = log(dist_metro_m),
  intersections = intersections_per_km2,
  log_pop_density = log(pop_density_2006),
  log_income = log(median_hh_income_2006),
  renter_share = renter_share_2006,
  carfree_share = carfree_commute_share_2006
)]
n_before <- dat[, .N, by = group]
dat <- dat[complete.cases(dat[, names(covariates), with = FALSE])]
cat("Sample before and after dropping missing covariates:\n")
print(merge(n_before, dat[, .(complete = .N), by = group], by = "group"))

# Borough fixed effects: a borough with no treated segment predicts treat = 0
# perfectly, so its segments cannot be matched. Keep boroughs with treated
# segments only, so the logit is well defined.
treated_boroughs <- dat[treat == 1, unique(borough)]
cat("\nSegments by borough (boroughs with treated segments are kept):\n")
print(dcast(dat[, .N, by = .(borough, group)], borough ~ group, fill = 0)[order(-treated)])
dat <- dat[borough %in% treated_boroughs]
dat[, borough := factor(borough)]
cat(sprintf("\nMatching sample: %d treated, %d candidate controls, %d boroughs\n",
            dat[treat == 1, .N], dat[treat == 0, .N], nlevels(dat$borough)))

# ---- Propensity score and matching -------------------------------------------

ps_formula <- reformulate(c(names(covariates), "borough"), response = "treat")
m <- matchit(ps_formula, data = as.data.frame(dat), method = "nearest",
             distance = "glm", link = "linear.logit", ratio = match_ratio,
             replace = FALSE, caliper = caliper_sd, std.caliper = TRUE)
print(m)

cat("\nPropensity-score logit (borough FE not shown):\n")
print(coef(summary(m$model))[c("(Intercept)", names(covariates)), ], digits = 3)

bal <- summary(m, un = TRUE, standardize = TRUE)
cat("\nBalance: standardized mean differences before and after matching\n")
smd <- data.table(
  variable = c("distance", names(covariates)),
  label = c("Propensity score (logit)", unname(covariates)),
  smd_before = bal$sum.all[c("distance", names(covariates)), "Std. Mean Diff."],
  smd_after = bal$sum.matched[c("distance", names(covariates)), "Std. Mean Diff."],
  var_ratio_after = bal$sum.matched[c("distance", names(covariates)), "Var. Ratio"]
)
print(smd, digits = 3)
cat("\nSample sizes:\n")
print(bal$nn)

dat[, `:=`(logit_ps = m$distance, pscore = plogis(m$distance), weight = m$weights, subclass = m$subclass)]
matched <- dat[weight > 0]
cat(sprintf("\nMatched: %d treated, %d controls; %d treated dropped by the caliper\n",
            matched[treat == 1, .N], matched[treat == 0, .N],
            dat[treat == 1 & weight == 0, .N]))

# ---- Figure: propensity-score densities --------------------------------------

ink <- "#3a3a38"
ps_breaks <- c(0.0001, 0.001, 0.01, 0.05, 0.2, 0.5, 0.8)
stages <- c(all = "Before matching", matched = "After matching")
plot_ps <- rbind(
  dat[, .(logit_ps, weight = 1, group, stage = stages[["all"]])],
  matched[, .(logit_ps, weight, group, stage = stages[["matched"]])]
)
plot_ps[, `:=`(stage = factor(stage, levels = stages),
               group = factor(fifelse(group == "treated", "Treated", "Control"),
                              levels = c("Treated", "Control")))]
# Weights normalized within stage and group, so each density integrates to 1.
plot_ps[, weight := weight / sum(weight), by = .(stage, group)]
counts <- plot_ps[, .N, by = .(stage, group)]
counts <- dcast(counts, stage ~ group, value.var = "N")
counts[, text := sprintf("Treated: %s\nControl: %s",
                         format(Treated, big.mark = ","), format(Control, big.mark = ","))]

fig <- ggplot(plot_ps, aes(logit_ps, weight = weight, colour = group, fill = group)) +
  geom_density(alpha = 0.25, linewidth = 0.6) +
  geom_text(data = counts, aes(x = -Inf, y = Inf, label = text), inherit.aes = FALSE,
            hjust = -0.1, vjust = 1.3, size = 2.8, colour = ink, lineheight = 1.05) +
  facet_wrap(~stage, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = c(Treated = "#0d366b", Control = "#86b6ef"), name = NULL) +
  scale_fill_manual(values = c(Treated = "#0d366b", Control = "#86b6ef"), name = NULL) +
  # Logit scale, labelled in probabilities: on the probability scale most controls
  # pile up near 0 and hide the treated distribution.
  scale_x_continuous(breaks = qlogis(ps_breaks), labels = formatC(ps_breaks, format = "fg")) +
  labs(
    title = "Propensity scores of treated and control street segments",
    x = "Propensity score, logit scale (probability of being within 200 m of a permanent pedestrianization)",
    y = "Density",
    caption = paste0(
      "Logit of treatment on log metro distance, intersection density, log population density, log median ",
      "household income, renter share and car-free commute share (2006 census, 500 m),\n",
      "mean log(1 + permits) in 2000-2003, and borough fixed effects (", nlevels(dat$borough),
      " boroughs with treated segments). Treated: segments within ", inner_radius,
      " m of a permanent pedestrianized segment, first exposed 2004-2017.\n",
      "Controls: segments with no pedestrianized segment within ", inner_radius, " m. ",
      match_ratio, ":1 nearest-neighbour matching without replacement, caliper ", caliper_sd,
      " SD of the logit score. Segments with permit coverage in every year 2000-2017.\n",
      "Source: Ville de Montréal (geobase, permis de construction, 2017 pedestrian-street catalog); ",
      "Statistics Canada 2006 Census via CensusMapper; OpenStreetMap."
    )
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    panel.grid.minor = element_blank(),
    strip.text = element_text(colour = ink, face = "bold", hjust = 0),
    axis.text = element_text(colour = ink, size = 8),
    axis.title = element_text(colour = ink, size = 9),
    legend.position = "top",
    legend.justification = "left",
    legend.text = element_text(colour = ink, size = 9),
    plot.title = element_text(size = 11, face = "bold", colour = "#1f1f1e"),
    plot.caption = element_text(size = 7, colour = "#6b6b68", hjust = 0)
  )
ggsave(fig_path, fig, width = 10, height = 5, device = "pdf")

# ---- Save --------------------------------------------------------------------

saveRDS(list(matchit = m, balance = smd, sample = dat, matched = matched),
        file.path(out_dir, "02_matching.rds"))
message("Saved ", fig_path)
