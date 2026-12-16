# Descriptive statistics for the paper: stylized facts on the permanent
# pedestrianization projects, the matched address sample and the permit
# outcomes, before any regression.
#
# Exhibits (titles and notes live in LaTeX, see text/descriptives_preview.tex):
# - Table 1  tables/tab_projects.tex: permanent projects by cohort group
# - Table 2  tables/tab_balance.tex: treated addresses vs matched and all
#            candidate controls, with normalized differences
# - Table 3  tables/tab_permit_outcomes.tex: permits per address-year by type,
#            matched address sample, 2000-2017
# - Fig 2    figures/fig_renovation_index.pdf: renovation-permit rate by year,
#            treated vs their own matched controls, one panel per cohort group,
#            indexed to 2000-2003
# - Appendix tables/tab_project_list.tex, tables/tab_match_rates.tex,
#            tables/tab_borough_coverage.tex, figures/fig_citywide_permits.pdf
#
# The matched sample is the one of analysis/04_matched_es_addresses.R
# (all uses), matched on the CNN location score. This script reads its saved output and never redoes
# the matching.
#
# Run from the repository root, after 04_matched_es_addresses.R:
#   Rscript analysis/05_descriptives.R

suppressPackageStartupMessages({
  library(sf)
  library(data.table)
  library(kableExtra)
  library(ggplot2)
})
source(file.path("figures", "fig_style.R"))

# ---- Settings ----------------------------------------------------------------

matched_path  <- file.path("analysis", "output", "04_matched_es_addresses.rds")
counts_path   <- file.path("data", "processed", "address_permit_counts.csv")
segments_path <- file.path("data", "processed", "montreal_street_segments.gpkg")
projects_path <- file.path("data", "processed", "pedestrianization_project_matches.csv")
crosswalk_path <- file.path("data", "processed", "pedestrianization_segment_crosswalk.csv")
permit_seg_path  <- file.path("data", "processed", "permit_segment_matches.csv")
permit_addr_path <- file.path("data", "processed", "permit_address_matches.csv")
coverage_path <- file.path("data", "processed", "permit_borough_coverage.csv")
tab_dir <- "tables"
fig_dir <- "figures"
years     <- 2000:2017
pre_years <- 2000:2003
city_years <- 1990:2025   # citywide trends; 2026 is a partial year
permanent_modes <- c("Permanent", "Temporaire à permanent")
group_levels <- c("Before 2000", cohort_groups, "Year unknown")
permit_types <- c(
  construction   = "New construction",
  transformation = "Renovation",
  demolition     = "Demolition",
  certificate    = "Certificate of authorization",
  total          = "All permits"
)
type_codes <- c(CO = "construction", TR = "transformation", DE = "demolition", CA = "certificate")
dir.create(tab_dir, showWarnings = FALSE)

# Display group of a catalog year: before 2000, the four cohort groups, unknown.
display_group <- function(year) {
  g <- as.character(cohort_group_of(year))
  g[!is.na(year) & year < 2000] <- "Before 2000"
  g[is.na(year)] <- "Year unknown"
  factor(g, group_levels)
}

# Negative numbers get a LaTeX minus sign, and values that round to zero lose
# their sign, so no "-0.00" (tables with negatives need escape = FALSE).
fmt <- function(x, digits = 2) {
  x <- round(x, digits) + 0  # + 0 turns -0 into 0
  out <- formatC(abs(x), format = "f", digits = digits, big.mark = ",")
  out <- ifelse(!is.na(x) & x < 0, paste0("$-$", out), out)
  ifelse(is.na(x), "", out)
}
fmt_int <- function(x) formatC(x, format = "d", big.mark = ",")

write_tex <- function(k, name) {
  path <- file.path(tab_dir, name)
  writeLines(as.character(k), path)
  message("Saved ", path)
}

# ---- Matched address sample --------------------------------------------------

matched <- readRDS(matched_path)
addr <- as.data.table(matched$sample)
addr[, row := .I]
stopifnot(nrow(addr) == nrow(matched$matchit$X))

# Each control inherits the cohort of the treated address it is matched to
# (3:1 without replacement, so each control has exactly one).
mm <- matched$matchit$match.matrix
pairs <- data.table(treated_row = as.integer(rownames(mm))[row(mm)],
                    control_row = as.integer(mm))[!is.na(control_row)]
stopifnot(!anyDuplicated(pairs$control_row))
addr[, cohort := fifelse(treat == 1, first_year, NA_real_)]
addr[pairs$control_row, cohort := addr$first_year[pairs$treated_row]]
ms <- addr[weight > 0]
stopifnot(!anyNA(ms$cohort))
ms[, cohort_group := cohort_group_of(cohort)]
cat(sprintf("Matched sample: %d treated, %d controls (of %d treated, %d candidate controls)\n",
            ms[treat == 1, .N], ms[treat == 0, .N], addr[treat == 1, .N], addr[treat == 0, .N]))

counts <- fread(counts_path, select = c("ID_ADRESSE", "year", paste0("permits_", names(permit_types))))
panel <- CJ(ID_ADRESSE = ms$ID_ADRESSE, year = years)
panel <- counts[panel, on = .(ID_ADRESSE, year)]
for (v in paste0("permits_", names(permit_types))) set(panel, which(is.na(panel[[v]])), v, 0L)
panel <- ms[, .(ID_ADRESSE, treat, weight, cohort, cohort_group)][panel, on = "ID_ADRESSE"]
panel[, reno := as.integer(permits_transformation > 0)]
stopifnot(nrow(panel) == nrow(ms) * length(years))
# Same pre-period rates as the log of 04 (0.0361 treated, 0.0348 controls).
print(panel[year %in% pre_years, .(pre_reno_rate = mean(reno)), by = treat])

# ---- Table 1: permanent projects by cohort group -----------------------------

projects <- fread(projects_path, encoding = "UTF-8")[MODE_IMPLANTATION %in% permanent_modes]
projects[, `:=`(name = trimws(gsub("\\s+", " ", NOM_PROJET)),
                group = display_group(year_first),
                temp_to_perm = MODE_IMPLANTATION == "Temporaire à permanent",
                phase_gap = year_permanent - year_first)]

segments <- st_read(segments_path, layer = "segments", quiet = TRUE) |> st_drop_geometry() |> as.data.table()
perm_segs <- segments[ever_treated == 1]
perm_segs[, `:=`(group = display_group(treatment_year),
                 borough = fifelse(ARR_GCH %in% c("", "N/A") | is.na(ARR_GCH), ARR_DRT, ARR_GCH))]

col_stat <- function(g) {
  p <- if (g == "Total") projects else projects[group == g]
  s <- if (g == "Total") perm_segs else perm_segs[group == g]
  t <- if (g == "Total") ms[treat == 1] else ms[treat == 1 & as.character(cohort_group) == g]
  in_sample <- g %in% c(cohort_groups, "Total")
  c(fmt_int(nrow(p)),
    fmt_int(nrow(s)),
    fmt(sum(s$segment_length_m) / 1000, 1),
    fmt(mean(p$temp_to_perm), 2),
    if (any(p$temp_to_perm & !is.na(p$phase_gap))) fmt(mean(p$phase_gap[p$temp_to_perm], na.rm = TRUE), 1) else "--",
    fmt_int(uniqueN(s$borough[!s$borough %in% c("", "N/A")])),
    if (in_sample) fmt_int(nrow(t)) else "--")
}
tab1_cols <- c(group_levels, "Total")
tab1 <- data.table(
  row = c("Projects", "Street segments", "Length (km)", "Temporary-to-permanent share",
          "Years, pilot to permanent", "Boroughs", "Treated addresses"),
  sapply(tab1_cols, col_stat)
)
print(tab1)
# Two-line headers for the long group names keep the table in the text width.
tab1_header <- tab1_cols
tab1_header[tab1_header == "Before 2000"]  <- "\\makecell[r]{Before\\\\2000}"
tab1_header[tab1_header == "Year unknown"] <- "\\makecell[r]{Year\\\\unknown}"
setnames(tab1, c("", tab1_header))
k1 <- kbl(tab1, format = "latex", booktabs = TRUE, escape = FALSE, linesep = "",
          align = c("l", rep("r", length(tab1_cols)))) |>
  add_header_above(c(" " = 2, "Estimation cohorts" = 4, " " = 2)) |>
  column_spec(c(2, 7), italic = TRUE)
write_tex(k1, "tab_projects.tex")

# ---- Table 2: balance --------------------------------------------------------

addr[, `:=`(dist_metro = exp(log_dist_metro), pop_density = exp(log_pop_density),
            income = exp(log_income) / 1000)]
balance_vars <- list(
  "A. Street and neighbourhood" = c(
    dist_metro      = "Distance to metro (m)",
    intersections   = "Intersections per km\\textsuperscript{2} (500 m)",
    pop_density     = "Population per km\\textsuperscript{2}",
    income          = "Median household income (\\$000)",
    renter_share    = "Renter share",
    carfree_share   = "Car-free commute share",
    road_local      = "Local street",
    road_collector  = "Collector",
    road_artery     = "Artery"),
  "B. Permit history, 2000--2003" = c(
    reno_2000 = "Renovation permit in 2000",
    reno_2001 = "Renovation permit in 2001",
    reno_2002 = "Renovation permit in 2002",
    reno_2003 = "Renovation permit in 2003",
    pre_any   = "Years with any permit (0--4)")
)
addr[, `:=`(road_local = as.numeric(road_group == "local"),
            road_collector = as.numeric(road_group == "collector"),
            road_artery = as.numeric(road_group == "artery"))]

wmean <- function(x, w) sum(w * x) / sum(w)
wsd <- function(x, w) sqrt(sum(w * (x - wmean(x, w))^2) / sum(w))
norm_diff <- function(xt, xc, wc = rep(1, length(xc))) {
  (mean(xt) - wmean(xc, wc)) / sqrt((var(xt) + wsd(xc, wc)^2) / 2)
}
tr <- addr[treat == 1 & weight > 0]     # matched treated addresses
mc <- addr[treat == 0 & weight > 0]     # matched controls, with matching weights
ac <- addr[treat == 0]                  # all candidate controls
bal_rows <- list()
for (panel_name in names(balance_vars)) {
  vars <- balance_vars[[panel_name]]
  for (v in names(vars)) {
    xt <- tr[[v]]; xm <- mc[[v]]; xa <- ac[[v]]
    d <- if (v %in% c("dist_metro", "pop_density")) 0 else 2
    bal_rows[[length(bal_rows) + 1]] <- data.table(
      panel = panel_name, label = vars[[v]],
      t_m = fmt(mean(xt), d), t_s = fmt(sd(xt), d),
      m_m = fmt(wmean(xm, mc$weight), d), m_s = fmt(wsd(xm, mc$weight), d),
      a_m = fmt(mean(xa), d), a_s = fmt(sd(xa), d),
      nd_all = fmt(norm_diff(xt, xa), 2),
      nd_matched = fmt(norm_diff(xt, xm, mc$weight), 2))
  }
}
bal <- rbindlist(bal_rows)
# Mean on one line, SD in parentheses on the next.
bal_tex <- rbindlist(lapply(seq_len(nrow(bal)), function(i) {
  r <- bal[i]
  data.table(v = c(r$label, ""),
             t = c(r$t_m, paste0("(", r$t_s, ")")),
             m = c(r$m_m, paste0("(", r$m_s, ")")),
             a = c(r$a_m, paste0("(", r$a_s, ")")),
             nd_a = c(r$nd_all, ""), nd_m = c(r$nd_matched, ""))
}))
n_row <- data.table(v = "Addresses", t = fmt_int(nrow(tr)), m = fmt_int(nrow(mc)),
                    a = fmt_int(nrow(ac)), nd_a = "", nd_m = "")
bal_tex <- rbind(bal_tex, n_row)
# Two-line headers (\makecell, LaTeX package makecell) keep the table in the text width.
setnames(bal_tex, c("", "Treated", "\\makecell[r]{Matched\\\\controls}",
                    "\\makecell[r]{All\\\\candidates}", "All", "Matched"))
n_a <- 2 * length(balance_vars[[1]])
n_b <- 2 * length(balance_vars[[2]])
k2 <- kbl(bal_tex, format = "latex", booktabs = TRUE, escape = FALSE, linesep = "",
          align = c("l", rep("r", 5))) |>
  add_header_above(c(" " = 1, "Means" = 3, "Normalized difference" = 2)) |>
  pack_rows(names(balance_vars)[1], 1, n_a, bold = TRUE, latex_gap_space = "0.4em", escape = FALSE) |>
  pack_rows(names(balance_vars)[2], n_a + 1, n_a + n_b, bold = TRUE, latex_gap_space = "0.6em", escape = FALSE) |>
  row_spec(n_a + n_b, extra_latex_after = "\\midrule")
write_tex(k2, "tab_balance.tex")
cat("\nBalance (normalized differences):\n")
print(bal[, .(label, nd_all, nd_matched)])

# ---- Table 3: permit outcomes ------------------------------------------------

addr_years <- panel
tab3 <- rbindlist(lapply(names(permit_types), function(t) {
  x <- addr_years[[paste0("permits_", t)]]
  ever <- addr_years[, .(e = any(get(paste0("permits_", t)) > 0)), by = ID_ADRESSE]$e
  data.table(type = permit_types[[t]],
             mean = fmt(mean(x), 3), sd = fmt(sd(x), 3),
             any = fmt(mean(x > 0), 3), ever = fmt(mean(ever), 3),
             p99 = fmt_int(as.integer(quantile(x, 0.99))), max = fmt_int(max(x)))
}))
setnames(tab3, c("Permit type", "Mean", "SD", "Share $>0$", "\\makecell[r]{Share of addresses\\\\ever $>0$}",
                 "99th pct.", "Max"))
print(tab3)
# A rule above the last row (all permits), set through linesep: row_spec's
# extra_latex_after leaves an empty row in tables without pack_rows.
rule_before_last <- function(n) c(rep("", n - 2), "\\midrule", "")
k3 <- kbl(tab3, format = "latex", booktabs = TRUE, escape = FALSE,
          linesep = rule_before_last(nrow(tab3)), align = c("l", rep("r", 6))) |>
  add_header_above(c(" " = 1, "Permits per address-year" = 3, " " = 1, "Per address-year" = 2))
write_tex(k3, "tab_permit_outcomes.tex")
n_addr_years <- nrow(addr_years)

# ---- Fig 2: renovation-permit rate by cohort group, indexed -----------------

rates <- panel[, .(rate = sum(weight * reno) / sum(weight)), by = .(cohort_group, treat, year)]
rates[, index := rate / mean(rate[year %in% pre_years]), by = .(cohort_group, treat)]
rates[, group := factor(fifelse(treat == 1, "Treated addresses", "Matched controls"),
                        c("Treated addresses", "Matched controls"))]
n_by_group <- ms[treat == 1, .N, by = cohort_group]
strip <- setNames(sprintf("Cohorts %s (%d treated addresses)", n_by_group$cohort_group, n_by_group$N),
                  n_by_group$cohort_group)
spans <- data.table(cohort_group = factor(cohort_groups, cohort_groups),
                    xmin = c(2004, 2010, 2014, 2016) - 0.5, xmax = c(2009, 2013, 2015, 2017) + 0.5)
fig2 <- ggplot(rates, aes(year, index)) +
  geom_rect(data = spans, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "#ececea") +
  geom_hline(yintercept = 1, colour = border_colour, linewidth = 0.3) +
  geom_line(aes(colour = group, linetype = group), linewidth = 0.55) +
  geom_point(aes(colour = group, shape = group), size = 1.3) +
  facet_wrap(~cohort_group, ncol = 2, labeller = as_labeller(strip)) +
  scale_colour_manual(values = c(treated_colour, control_colour), name = NULL) +
  scale_linetype_manual(values = c("solid", "22"), name = NULL) +
  scale_shape_manual(values = c(16, 17), name = NULL) +
  scale_x_continuous(breaks = seq(2000, 2016, 4), expand = expansion(add = 0.4)) +
  labs(x = NULL, y = "Renovation-permit rate (2000–03 mean = 1)") +
  theme_paper() +
  theme(legend.position = "bottom", panel.spacing.y = unit(0.8, "lines"))
save_pdf(fig2, file.path(fig_dir, "fig_renovation_index.pdf"), height = 4.6)
print(dcast(rates[year %in% pre_years], cohort_group + year ~ group, value.var = "rate"), digits = 3)

# ---- Appendix: list of permanent projects ------------------------------------

crosswalk <- fread(crosswalk_path, encoding = "UTF-8", colClasses = c(ID_TRC = "character"))
seg_borough <- perm_segs[, .(ID_TRC = as.character(ID_TRC), borough)]
proj_borough <- seg_borough[crosswalk[, .(ID_TRC, ID_PROJET)], on = "ID_TRC", nomatch = NULL][
  !borough %in% c("", "N/A"), .(borough = paste(sort(unique(borough)), collapse = "; ")), by = ID_PROJET]
plist <- proj_borough[projects, on = "ID_PROJET"]
setorder(plist, year_first, name, na.last = TRUE)
plist_tex <- plist[, .(
  Project = name,
  Borough = fifelse(is.na(borough), "--", borough),
  Type = fifelse(temp_to_perm, "Temp.\\ to perm.", "Permanent"),
  `First year` = fifelse(is.na(year_first), "--", as.character(year_first)),
  `\\makecell[r]{Permanent\\\\year}` = fifelse(is.na(year_permanent), "--", as.character(year_permanent)),
  Segments = matched_segment_count,
  `\\makecell[r]{Length\\\\(m)}` = fifelse(is.na(matched_length_m), "--", fmt(matched_length_m, 0)),
  Review = fifelse(needs_review, "yes", ""))]
plist_tex[, Project := gsub("&", "\\\\&", Project)]
k_pl <- kbl(plist_tex, format = "latex", booktabs = TRUE, escape = FALSE, linesep = "",
            longtable = TRUE, align = c("l", "l", "l", "r", "r", "r", "r", "c")) |>
  kable_styling(latex_options = "repeat_header", font_size = 8) |>
  column_spec(1:2, latex_column_spec = ">{\\\\raggedright\\\\arraybackslash\\\\hspace{0pt}}p{3.2cm}")
write_tex(k_pl, "tab_project_list.tex")

# ---- Appendix: permit match rates, 2000-2017 ---------------------------------

pseg <- fread(permit_seg_path, select = c("no_demande", "year", "permit_type", "method", "dist_to_permit_m"))
paddr <- fread(permit_addr_path, select = c("no_demande", "method", "dist_to_permit_m"))
setnames(paddr, c("method", "dist_to_permit_m"), c("addr_method", "addr_dist"))
pm <- paddr[pseg[year %in% years], on = "no_demande"]
pm[, type := factor(permit_types[type_codes[permit_type]], permit_types)]
match_tab <- function(d) {
  d[, .(Permits = fmt_int(.N),
        `Matched (\\%)` = fmt(100 * mean(method != "unmatched"), 1),
        `By address (\\%)` = fmt(100 * mean(method == "address"), 1),
        `Matched (\\%) ` = fmt(100 * mean(addr_method != "unmatched"), 1),
        `\\makecell[r]{Median\\\\distance (m)}` = fmt(median(addr_dist, na.rm = TRUE), 0))]
}
mt <- rbind(cbind(Type = levels(pm$type)[1:4], rbindlist(lapply(levels(pm$type)[1:4], function(t) match_tab(pm[type == t])))),
            cbind(Type = "All permits", match_tab(pm)))
print(mt)
k_mt <- kbl(mt, format = "latex", booktabs = TRUE, escape = FALSE,
            linesep = rule_before_last(nrow(mt)), align = c("l", rep("r", 5))) |>
  add_header_above(c(" " = 2, "Street segment" = 2, "Address point" = 2))
write_tex(k_mt, "tab_match_rates.tex")

# ---- Appendix: borough coverage ----------------------------------------------

cov <- fread(coverage_path, encoding = "UTF-8")[order(arrondissement)]
k_cov <- kbl(cov[, .(Borough = gsub(" - ", "--", arrondissement), `First year covered` = permit_start_year)],
             format = "latex", booktabs = TRUE, linesep = "", align = c("l", "r"))
write_tex(k_cov, "tab_borough_coverage.tex")

# ---- Appendix: citywide permits by type, 1990-2025 ---------------------------

city <- pseg[year %in% city_years, .N, by = .(year, permit_type)]
city[, type := factor(permit_types[type_codes[permit_type]], permit_types[1:4])]
type_cols <- setNames(c(viridisLite::plasma(3, begin = 0.02, end = 0.70), "#6e6e6a"),
                      c("Renovation", "New construction", "Demolition", "Certificate of authorization"))
fig_city <- ggplot(city, aes(year, N / 1000, colour = type, linetype = type)) +
  annotate("rect", xmin = min(years) - 0.5, xmax = max(years) + 0.5, ymin = -Inf, ymax = Inf,
           fill = "#ececea") +
  geom_line(linewidth = 0.6) +
  scale_colour_manual(values = type_cols, breaks = names(type_cols), name = NULL) +
  scale_linetype_manual(values = c(Renovation = "solid", `New construction` = "42",
                                   Demolition = "12", `Certificate of authorization` = "solid"),
                        breaks = names(type_cols), name = NULL) +
  scale_x_continuous(breaks = seq(1990, 2025, 5), expand = expansion(add = 0.5)) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Permits issued (thousands)") +
  theme_paper() +
  theme(legend.position = "bottom")
save_pdf(fig_city, file.path(fig_dir, "fig_citywide_permits.pdf"), height = 3.2)

# ---- Numbers for the LaTeX notes ---------------------------------------------

notes <- list(
  n_treated = nrow(tr), n_treated_all = addr[treat == 1, .N], n_matched_controls = nrow(mc),
  n_candidates = nrow(ac), n_addr_years = n_addr_years,
  pre_rate = panel[year %in% pre_years, .(rate = sum(weight * reno) / sum(weight)), by = treat]
)
str(notes)
saveRDS(list(tab1 = tab1, balance = bal, outcomes = tab3, rates = rates, match_rates = mt, notes = notes),
        file.path("analysis", "output", "05_descriptives.rds"))
