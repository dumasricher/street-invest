# Figure 3: where the matched address sample comes from.
# (a) 1 km grid cells (the clustering cells of script 04) shaded by the number
#     of matched control addresses, with the treated segments on top. The
#     extent covers every matched address. No streets, so the cells read.
# (b) A close-up of the central Plateau showing the treatment zone (within
#     50 m of a treated segment, cohorts 2004-2017), the area closed to
#     controls (within 200 m of any pedestrianization project), and the
#     treated and matched control addresses in the window.
#
# Run from the repository root, after analysis/04_matched_es_addresses.R
# (permanent treatment) and data/fetch_map_layers.R:
#   Rscript figures/map_matched_zones.R
#
# Output: figures/fig_map_matched_zones.pdf (caption and notes are in LaTeX)

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
source("figures/fig_style.R")

segments_path <- "data/processed/montreal_street_segments.gpkg"
points_path   <- "data/processed/address_points.gpkg"
matched_path  <- "analysis/output/04_matched_es_addresses.rds"
borough_path  <- "data/raw/admin_boundaries.geojson"
metro_path    <- "data/raw/metro_lines_osm.geojson"
out_path      <- "figures/fig_map_matched_zones.pdf"

treat_radius  <- 50     # must match script 04
control_clear <- 200    # must match script 04
grid_size     <- 1000   # must match script 04
pad           <- 600    # m around the matched sample in panel (a)
closeup_borough <- "Le Plateau-Mont-Royal"
closeup_size  <- c(3400, 2800)  # m, width and height of panel (b)

# ---- Data --------------------------------------------------------------------

segments <- st_read(segments_path, layer = "segments", quiet = TRUE)
crs <- st_crs(segments)
boroughs <- st_read(borough_path, quiet = TRUE) |> st_transform(crs)
metro    <- st_read(metro_path, quiet = TRUE) |> st_transform(crs)

matched <- readRDS(matched_path)$sample
matched <- matched[weight > 0, .(ID_ADRESSE, group, grid)]
pts <- st_read(points_path, layer = "address_points", quiet = TRUE) |>
  select(ID_ADRESSE) |>
  inner_join(matched, by = "ID_ADRESSE")
stopifnot(nrow(pts) == nrow(matched))
message("Matched addresses: ", sum(pts$group == "treated"), " treated, ",
        sum(pts$group == "control"), " controls")

# Treated segments: permanent, cohort 2004-2017 (the ones that define treated
# addresses). Every pedestrianization project, of either type and any year,
# keeps controls 200 m away.
treated_seg <- segments |>
  filter(ever_treated == 1, treatment_year_missing == 0,
         treatment_year >= 2004, treatment_year <= 2017)
project_seg <- segments |> filter(ever_treated == 1 | seasonal_segment == 1)

# ---- Panel (a): grid cells -----------------------------------------------------

xy <- st_coordinates(pts)
cells <- data.table(gx = floor(xy[, 1] / grid_size), gy = floor(xy[, 2] / grid_size),
                    group = pts$group)
cells <- cells[, .(controls = sum(group == "control"), treated = sum(group == "treated")),
               by = .(gx, gy)]
stopifnot(nrow(cells) == uniqueN(matched$grid))
cell_poly <- st_sfc(lapply(seq_len(nrow(cells)), function(i) {
  x0 <- cells$gx[i] * grid_size; y0 <- cells$gy[i] * grid_size
  st_polygon(list(rbind(c(x0, y0), c(x0 + grid_size, y0), c(x0 + grid_size, y0 + grid_size),
                        c(x0, y0 + grid_size), c(x0, y0))))
}), crs = crs)
cells <- st_sf(cells, geometry = cell_poly)
control_bins <- c(0, 4, 9, 24, Inf)
control_labels <- c("1–4", "5–9", "10–24", "25 or more")
cells$control_bin <- cut(cells$controls, control_bins, labels = control_labels)
bin_fills <- setNames(c("#e4e4e1", "#bdbdb9", "#8e8e8a", "#5a5a57"), control_labels)

b <- st_bbox(pts)
extent_a <- st_bbox(c(xmin = b[["xmin"]] - pad, ymin = b[["ymin"]] - pad,
                      xmax = b[["xmax"]] + pad, ymax = b[["ymax"]] + pad), crs = crs)

# ---- Panel (b): close-up -------------------------------------------------------

in_borough <- treated_seg[treated_seg$ARR_GCH == closeup_borough |
                            treated_seg$ARR_DRT == closeup_borough, ]
stopifnot(nrow(in_borough) > 0)
centre <- st_coordinates(st_centroid(st_union(in_borough)))
extent_b <- st_bbox(c(xmin = centre[1] - closeup_size[1] / 2,
                      xmax = centre[1] + closeup_size[1] / 2,
                      ymin = centre[2] - closeup_size[2] / 2,
                      ymax = centre[2] + closeup_size[2] / 2), crs = crs)
window <- st_as_sfc(extent_b)

clip <- function(x) suppressWarnings(st_intersection(x, window))
treat_zone <- st_union(st_buffer(st_geometry(treated_seg), treat_radius))
closed_area <- st_union(st_buffer(st_geometry(project_seg), control_clear))
closed_ring <- st_difference(closed_area, treat_zone)
pts_b <- pts[lengths(st_intersects(pts, window)) > 0, ]
message("Close-up: ", sum(pts_b$group == "treated"), " treated, ",
        sum(pts_b$group == "control"), " matched controls")

# ---- Plot ----------------------------------------------------------------------

crop <- function(x, box) suppressWarnings(st_crop(x, box))
base_layers <- function(box, streets = TRUE) {
  list(
    if (streets) geom_sf(data = crop(st_geometry(segments), box), colour = street_colour,
                         linewidth = 0.15),
    geom_sf(data = boroughs, fill = NA, colour = border_colour, linewidth = 0.25),
    geom_sf(data = metro, colour = metro_colour, linewidth = 0.35, linetype = "22")
  )
}
frame <- function(box) {
  list(coord_sf(xlim = c(box[["xmin"]], box[["xmax"]]), ylim = c(box[["ymin"]], box[["ymax"]]),
                expand = FALSE, datum = NA),
       theme_map(),
       theme(panel.border = element_rect(fill = NA, colour = ink, linewidth = 0.3),
             legend.position = "bottom", legend.direction = "vertical",
             legend.title = element_text(size = base_size - 1),
             legend.key.size = unit(0.8, "lines")))
}
scale_bar <- function(box, km, inset = 0.06) {
  x0 <- box[["xmin"]] + inset * (box[["xmax"]] - box[["xmin"]])
  y0 <- box[["ymin"]] + inset * (box[["ymax"]] - box[["ymin"]])
  list(annotate("rect", xmin = x0 - 80, xmax = x0 + km * 1000 + 80, ymin = y0 - 60,
                ymax = y0 + 0.07 * (box[["ymax"]] - box[["ymin"]]), fill = "white", alpha = 0.8),
       annotate("segment", x = x0, xend = x0 + km * 1000, y = y0, yend = y0,
                colour = ink, linewidth = 0.5),
       annotate("text", x = x0 + km * 500, y = y0, vjust = -0.6, label = paste(km, "km"),
                family = font_family, size = 2.8, colour = ink))
}

panel_a <- ggplot() +
  geom_sf(data = cells, aes(fill = control_bin), colour = "white", linewidth = 0.2) +
  base_layers(extent_a, streets = FALSE) +
  geom_sf(data = treated_seg, colour = treated_colour, linewidth = 1.3, lineend = "round") +
  geom_sf(data = window, fill = NA, colour = ink, linewidth = 0.4) +
  scale_fill_manual(values = bin_fills, name = "Matched controls in 1 km cell", drop = FALSE) +
  frame(extent_a) +
  scale_bar(extent_a, 2) +
  labs(tag = "(a)")

pts_b$group <- factor(pts_b$group, levels = c("treated", "control"),
                      labels = c("Treated address", "Matched control"))
zones <- st_sf(zone = factor(c("Treatment zone (within 50 m)",
                               "No controls (within 200 m of a project)"),
                             levels = c("Treatment zone (within 50 m)",
                                        "No controls (within 200 m of a project)")),
               geometry = c(clip(treat_zone), clip(closed_ring)))
panel_b <- ggplot() +
  base_layers(extent_b) +
  geom_sf(data = zones, aes(fill = zone), colour = NA) +
  geom_sf(data = crop(st_geometry(treated_seg), extent_b), colour = treated_colour,
          linewidth = 1.1, lineend = "round") +
  geom_sf(data = pts_b, aes(shape = group, colour = group), size = 0.7, stroke = 0.35) +
  scale_fill_manual(values = setNames(c(accent_light, "#d9d9d5"), levels(zones$zone)),
                    name = NULL) +
  scale_colour_manual(values = c("Treated address" = treated_colour,
                                 "Matched control" = control_colour), name = NULL) +
  scale_shape_manual(values = c("Treated address" = 16, "Matched control" = 2), name = NULL) +
  guides(fill = guide_legend(order = 1, override.aes = list(colour = NA)),
         colour = guide_legend(order = 2, override.aes = list(size = 1.6)),
         shape = guide_legend(order = 2)) +
  frame(extent_b) +
  scale_bar(extent_b, 0.5) +
  labs(tag = "(b)")

aspect <- function(b) (b[["ymax"]] - b[["ymin"]]) / (b[["xmax"]] - b[["xmin"]])
fig <- (panel_a | panel_b) +
  plot_layout(widths = c(1 / aspect(extent_a), 1 / aspect(extent_b))) &
  theme(plot.tag = element_text(size = base_size, family = font_family, colour = ink),
        plot.tag.position = "topleft", plot.tag.location = "margin",
        plot.margin = margin(2, 4, 2, 2))

panel_w <- text_width / (1 / aspect(extent_a) + 1 / aspect(extent_b))
save_pdf(fig, out_path, height = panel_w + 0.9)
