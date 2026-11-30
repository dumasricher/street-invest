# Building permits per year at addresses near pedestrianized streets,
# 2000-2017, by distance ring: within 200 m of a permanently pedestrianized
# segment, 200 m to 1 km, and 1 km to 2 km.
#
# Distance is measured from each permit's point (longitude/latitude) to the
# nearest permanent, dated pedestrianized segment (the coloured and dark grey
# segments of fig_map_projects.pdf), all treated as of 2017. Permits without
# coordinates use the distance from their matched segment. To keep the areas
# fixed over time, permits are kept only if their matched segment is in the
# permit coverage (permits_observed == 1) in every year; otherwise boroughs
# entering the coverage late (Outremont in 2016, Montreal-Nord in 2004, ...)
# show up as jumps.
#
# Run from the repository root, after data/clean_montreal_street_panel.R:
#   Rscript figures/permits_near_pedestrianized.R
#
# Output: figures/permits_near_pedestrianized.pdf

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(data.table)
})

# ---- Settings ----------------------------------------------------------------

permits_path  <- file.path("data", "raw", "permis-construction.csv")
matches_path  <- file.path("data", "processed", "permit_segment_matches.csv")
panel_path    <- file.path("data", "processed", "montreal_street_segment_panel.csv")
segments_path <- file.path("data", "processed", "montreal_street_segments.gpkg")
out_path      <- file.path("figures", "permits_near_pedestrianized.pdf")
years         <- 2000:2017
ring_breaks   <- c(0, 200, 1000, 2000)  # distance rings, metres
index_base    <- 2000:2003  # before the first in-panel pedestrianization (2004)
crs_metric    <- 32188

# ---- Data --------------------------------------------------------------------

segments <- st_read(segments_path, layer = "segments", quiet = TRUE)
ped <- segments |> filter(ever_treated == 1, !is.na(treatment_year))
ped_years <- table(cut(ped$treatment_year, c(-Inf, 1999, 2017),
                       labels = c("before 2000", "2004-2017")))

permits <- fread(permits_path, select = c("no_demande", "id_permis", "longitude", "latitude"),
                 colClasses = c(no_demande = "character", id_permis = "character"))
matches <- fread(matches_path, select = c("no_demande", "id_permis", "year", "ID_TRC"),
                 colClasses = c(no_demande = "character", id_permis = "character",
                                ID_TRC = "character"))
panel <- fread(panel_path, select = c("ID_TRC", "year", "permits_observed"),
               colClasses = c(ID_TRC = "character"))
# A permit is identified by (no_demande, id_permis); id_permis alone repeats.
permit_key <- c("no_demande", "id_permis")
stopifnot(!anyDuplicated(permits, by = permit_key),
          !anyDuplicated(matches, by = permit_key))

always_observed <- panel[year %in% years, .(all_years = sum(permits_observed) == length(years)),
                         by = ID_TRC][all_years == TRUE, ID_TRC]
sample <- matches[year %in% years & ID_TRC %in% always_observed] |>
  merge(permits, by = permit_key)
has_xy <- !is.na(sample$longitude) & !is.na(sample$latitude)
cat(sprintf("Observed permits %d-%d: %d; without coordinates (matched segment used): %d (%.2f%%)\n",
            min(years), max(years), nrow(sample), sum(!has_xy), 100 * mean(!has_xy)))

dist_to_ped <- function(geom) {
  as.numeric(st_distance(geom, st_geometry(ped)[st_nearest_feature(geom, ped)],
                         by_element = TRUE))
}
sample$dist_m <- NA_real_
pts <- st_as_sf(sample[has_xy], coords = c("longitude", "latitude"), crs = 4326) |>
  st_transform(crs_metric)
sample$dist_m[has_xy] <- dist_to_ped(st_geometry(pts))
# Permits without a point: distance from their matched segment.
seg_dist <- setNames(dist_to_ped(st_geometry(segments)), segments$ID_TRC)
sample$dist_m[!has_xy] <- seg_dist[sample$ID_TRC[!has_xy]]
stopifnot(!anyNA(sample$dist_m))

dist_label <- function(m) ifelse(m < 1000, paste(m, "m"), paste(m / 1000, "km"))
ring_levels <- c(paste("Within", dist_label(ring_breaks[2])),
                 paste(dist_label(head(ring_breaks[-1], -1)), "to",
                       dist_label(ring_breaks[-(1:2)])))
series <- sample[dist_m <= max(ring_breaks)] |>
  _[, ring := cut(dist_m, ring_breaks, labels = ring_levels, include.lowest = TRUE)] |>
  _[, .(permits = .N), by = .(ring, year)] |>
  _[CJ(ring = factor(ring_levels, levels = ring_levels), year = years),
    on = .(ring, year)] |>
  _[is.na(permits), permits := 0L] |>
  _[, index := 100 * permits / mean(permits[year %in% index_base]), by = ring]
setorder(series, ring, year)
print(dcast(series, year ~ ring, value.var = "permits"))

# ---- Figure ------------------------------------------------------------------

ink <- "#3a3a38"
ring_colours <- setNames(c("#0d366b", "#3987e5", "#86b6ef"), ring_levels)
first_year <- min(ped$treatment_year[ped$treatment_year >= min(years)])

base_theme <- theme_minimal(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text = element_text(colour = ink),
    axis.title = element_text(colour = ink, size = 9),
    plot.title = element_text(size = 10, face = "bold", colour = ink),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(colour = ink)
  )

line_layers <- list(
  geom_vline(xintercept = first_year - 0.5, colour = "#9a9a96",
             linewidth = 0.3, linetype = "22"),
  geom_line(linewidth = 0.8),
  geom_point(size = 1.3),
  scale_colour_manual(values = ring_colours),
  scale_x_continuous(breaks = seq(2000, 2017, 2), expand = expansion(add = 0.4)),
  labs(x = "Year of permit issue", colour = NULL)
)

levels_plot <- ggplot(series, aes(year, permits, colour = ring)) +
  line_layers +
  scale_y_continuous(labels = scales::label_comma(), limits = c(0, NA),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Permits issued", y = "Number of permits") +
  base_theme

index_plot <- ggplot(series, aes(year, index, colour = ring)) +
  geom_hline(yintercept = 100, colour = "#c9c9c6", linewidth = 0.3) +
  line_layers +
  labs(title = sprintf("Indexed to %d-%d average", min(index_base), max(index_base)),
       y = sprintf("Index (%d-%d = 100)", min(index_base), max(index_base))) +
  base_theme

fig <- (levels_plot | index_plot) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Building permits near pedestrianized streets in Montreal, 2000-2017",
    caption = paste0(
      "Distance from the permit address point to the nearest of the ", nrow(ped),
      " permanent, dated pedestrianized segments (", ped_years[["before 2000"]],
      " before 2000, ", ped_years[["2004-2017"]], " in 2004-2017; all as of 2017).\n",
      "Dashed line: first in-panel pedestrianization (", first_year, "). ",
      "Permits without coordinates use their matched street segment. \nOnly segments in the ",
      "permit coverage in every year 2000-2017 (Outremont, Montréal-Nord, Saint-Léonard and Pierrefonds-Roxboro excluded).\nSource: Ville de Montréal, permis de construction; ",
      "2017 pedestrian-street catalog."
    ),
    theme = theme(
      plot.title = element_text(size = 13, face = "bold", colour = "#1f1f1e"),
      plot.caption = element_text(size = 7.5, colour = "#6b6b68", hjust = 0)
    )
  ) &
  theme(legend.position = "bottom")

ggsave(out_path, fig, width = 10, height = 5, device = "pdf")
message("Saved ", out_path)
