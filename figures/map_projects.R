# Figure 1: where and when Montreal's permanent pedestrianization projects
# were built. Panel (a) shows all permanent segments, cropped to the area they
# cover; panel (b) magnifies the central cluster (the box in panel a).
# Segments in the estimation cohorts (2004-2017) are coloured by cohort group;
# those built before 2000 or with no catalog year are thin greys. Faint
# context: geobase streets, borough outlines, metro tracks. Seasonal projects
# are left out.
#
# Run from the repository root, after data/clean_montreal_street_panel.R and
# data/fetch_map_layers.R:
#   Rscript figures/map_projects.R
#
# Output: figures/fig_map_projects.pdf (caption and notes are in LaTeX)

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("figures/fig_style.R")

segments_path <- "data/processed/montreal_street_segments.gpkg"
borough_path  <- "data/raw/admin_boundaries.geojson"
metro_path    <- "data/raw/metro_lines_osm.geojson"
out_path      <- "figures/fig_map_projects.pdf"

pad_overview <- 800    # m around all permanent segments
pad_zoom     <- 250    # m around the central cluster
cluster_km   <- 2.5    # central cluster: segments within this of the densest point

# ---- Data --------------------------------------------------------------------

segments <- st_read(segments_path, layer = "segments", quiet = TRUE)
crs <- st_crs(segments)

group_levels <- c("Before 2000", cohort_groups, "Year unknown")
ped <- segments |>
  filter(ever_treated == 1) |>
  mutate(group = case_when(
    treatment_year_missing == 1 ~ "Year unknown",
    treatment_year < 2000       ~ "Before 2000",
    TRUE                        ~ as.character(cohort_group_of(treatment_year))
  ))
stopifnot(!anyNA(ped$group), all(ped$group %in% group_levels))
ped$group <- factor(ped$group, levels = group_levels)
counts <- table(ped$group)

boroughs <- st_read(borough_path, quiet = TRUE) |> st_transform(crs)
metro    <- st_read(metro_path, quiet = TRUE) |> st_transform(crs)

# ---- Extents -----------------------------------------------------------------

box_around <- function(x, pad) {
  b <- st_bbox(x)
  st_bbox(c(xmin = b[["xmin"]] - pad, ymin = b[["ymin"]] - pad,
            xmax = b[["xmax"]] + pad, ymax = b[["ymax"]] + pad), crs = crs)
}
overview <- box_around(ped, pad_overview)

# Central cluster: segments within cluster_km of the segment with the most
# permanent segments around it.
cent <- st_centroid(st_geometry(ped))
near <- st_is_within_distance(cent, cent, dist = cluster_km * 1000)
core <- cent[which.max(lengths(near))]
in_cluster <- as.numeric(st_distance(cent, core)) <= cluster_km * 1000
zoom <- box_around(ped[in_cluster, ], pad_zoom)
message("Central cluster: ", sum(in_cluster), " of ", nrow(ped), " segments")

crop <- function(x, box) suppressWarnings(st_crop(x, box))
streets_overview <- crop(st_geometry(segments), overview)
streets_zoom     <- crop(st_geometry(segments), zoom)

# ---- Layers ------------------------------------------------------------------

values <- c(outside_colours["Before 2000"], cohort_colours, outside_colours["Year unknown"])
widths <- c("Before 2000" = 0.45, setNames(rep(1, 4), cohort_groups), "Year unknown" = 0.45)
labels <- sprintf("%s (%d)", group_levels, as.integer(counts[group_levels]))

# Projects outside the estimation cohorts go under the coloured ones.
ped <- ped |> arrange(group %in% cohort_groups)

map_panel <- function(streets, box, scale) {
  ggplot() +
    geom_sf(data = streets, colour = street_colour, linewidth = 0.08 * scale) +
    geom_sf(data = boroughs, fill = NA, colour = border_colour, linewidth = 0.25) +
    geom_sf(data = metro, colour = metro_colour, linewidth = 0.35,
            linetype = "22") +
    geom_sf(data = ped, aes(colour = group, linewidth = group), lineend = "round") +
    scale_colour_manual(values = values, breaks = group_levels, labels = labels,
                        drop = FALSE, name = NULL) +
    scale_linewidth_manual(values = widths * scale, breaks = group_levels,
                           labels = labels, drop = FALSE, name = NULL) +
    coord_sf(xlim = c(box[["xmin"]], box[["xmax"]]),
             ylim = c(box[["ymin"]], box[["ymax"]]),
             expand = FALSE, datum = NA) +
    theme_map() +
    theme(panel.border = element_rect(fill = NA, colour = ink, linewidth = 0.3))
}

scale_bar <- function(box, km, inset = 0.06) {
  x0 <- box[["xmin"]] + inset * (box[["xmax"]] - box[["xmin"]])
  y0 <- box[["ymin"]] + inset * (box[["ymax"]] - box[["ymin"]])
  list(
    annotate("segment", x = x0, xend = x0 + km * 1000, y = y0, yend = y0,
             colour = ink, linewidth = 0.5),
    annotate("text", x = x0 + km * 500, y = y0, vjust = -0.6,
             label = paste(km, "km"), family = font_family, size = 2.8,
             colour = ink)
  )
}

zoom_outline <- st_as_sfc(zoom)
panel_a <- map_panel(streets_overview, overview, scale = 1.5) +
  geom_sf(data = zoom_outline, fill = NA, colour = ink, linewidth = 0.4) +
  coord_sf(xlim = c(overview[["xmin"]], overview[["xmax"]]),
           ylim = c(overview[["ymin"]], overview[["ymax"]]),
           expand = FALSE, datum = NA, default = TRUE) +
  scale_bar(overview, 2) +
  labs(tag = "(a)")
panel_b <- map_panel(streets_zoom, zoom, scale = 1.5) +
  scale_bar(zoom, 0.5) +
  labs(tag = "(b)")

aspect <- function(b) (b[["ymax"]] - b[["ymin"]]) / (b[["xmax"]] - b[["xmin"]])
fig <- (panel_a + panel_b) +
  plot_layout(widths = c(1 / aspect(overview), 1 / aspect(zoom)), guides = "collect") &
  guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 1.6))) &
  theme(legend.position = "bottom",
        plot.tag = element_text(size = base_size, family = font_family, colour = ink),
        plot.tag.position = "topleft",
        plot.tag.location = "margin",
        plot.margin = margin(2, 4, 2, 2))

# Height: the taller panel's aspect at the shared width, plus the legend.
panel_w <- text_width / (1 / aspect(overview) + 1 / aspect(zoom))
save_pdf(fig, out_path, height = panel_w + 0.5)
