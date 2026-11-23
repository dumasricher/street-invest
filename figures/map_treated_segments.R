# Map of permanently pedestrianized street segments with a known year,
# colored by first year of implementation, over the full Montreal geobase
# network in light grey. Seasonal and undated projects are left out.
#
# Run from the repository root, after data/clean_montreal_street_panel.R:
#   Rscript figures/map_treated_segments.R
#
# Output: figures/map_treated_segments.pdf

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

segments_path <- "data/processed/montreal_street_segments.gpkg"
out_path <- "figures/map_treated_segments.pdf"

segments <- st_read(segments_path, layer = "segments", quiet = TRUE)

# Ordinal year bins (first year of implementation). Pre-2000 projects are
# treated for the whole 2000-2017 panel. Seasonal closures recur every summer
# from their first year.
classes <- c(
  "Permanent, before 2000"   = "#86b6ef",
  "Permanent, 2004-2009"     = "#3987e5",
  "Permanent, 2010-2013"     = "#256abf",
  "Permanent, 2014-2015"     = "#184f95",
  "Permanent, 2016-2017"     = "#0d366b"
)

# Permanent segments with a known catalog year only.
ped <- segments |>
  filter(ever_treated == 1, !is.na(treatment_year)) |>
  mutate(class = case_when(
    treatment_year < 2000  ~ "Permanent, before 2000",
    treatment_year <= 2009 ~ "Permanent, 2004-2009",
    treatment_year <= 2013 ~ "Permanent, 2010-2013",
    treatment_year <= 2015 ~ "Permanent, 2014-2015",
    TRUE                   ~ "Permanent, 2016-2017"
  )) |>
  mutate(class = factor(class, levels = names(classes)))

counts <- table(ped$class)
classes <- classes[counts[names(classes)] > 0]
legend_labels <- setNames(
  paste0(sub("^Permanent, ", "", names(classes)), " (",
         as.integer(counts[names(classes)]), ")"),
  names(classes)
)

# Everything else (including seasonal and undated segments) is background.
background <- segments |> filter(!ID_TRC %in% ped$ID_TRC)

# Zoom window: central area where most pedestrianized segments are, padded.
cent <- st_coordinates(st_point_on_surface(st_geometry(ped)))
pad <- 700
zoom <- c(
  xmin = unname(quantile(cent[, 1], 0.05)) - pad,
  xmax = unname(quantile(cent[, 1], 0.95)) + pad,
  ymin = unname(quantile(cent[, 2], 0.05)) - pad,
  ymax = unname(quantile(cent[, 2], 0.95)) + pad
)
zoom_box <- st_as_sfc(st_bbox(zoom, crs = st_crs(segments)))

ink <- "#3a3a38"
base_theme <- theme_void(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    plot.title = element_text(size = 10, face = "bold", colour = ink,
                              margin = margin(b = 4)),
    legend.title = element_text(size = 9, colour = ink),
    legend.text = element_text(size = 8.5, colour = ink),
    legend.key.width = unit(1.4, "lines")
  )

color_scale <- scale_colour_manual(
  values = classes, labels = legend_labels, breaks = names(classes),
  name = "First year of implementation\n(number of segments)"
)

map_layers <- function(bg_width, ped_width) {
  list(
    geom_sf(data = background, colour = "#d6d6d3", linewidth = bg_width),
    geom_sf(data = ped, aes(colour = class), linewidth = ped_width,
            lineend = "round"),
    color_scale
  )
}

overview <- ggplot() +
  map_layers(0.08, 1.1) +
  geom_sf(data = zoom_box, fill = NA, colour = ink, linewidth = 0.35,
          linetype = "22") +
  guides(colour = "none") +
  coord_sf(datum = NA, expand = FALSE) +
  labs(title = "Island of Montreal") +
  base_theme

zoomed <- ggplot() +
  map_layers(0.15, 1.6) +
  guides(colour = guide_legend(override.aes = list(linewidth = 1.6))) +
  coord_sf(xlim = zoom[c("xmin", "xmax")], ylim = zoom[c("ymin", "ymax")],
           datum = NA, expand = FALSE) +
  labs(title = "Central neighbourhoods (dashed box)") +
  base_theme +
  theme(panel.border = element_rect(fill = NA, colour = ink,
                                    linewidth = 0.35, linetype = "22"))

fig <- (overview | zoomed) +
  plot_layout(guides = "collect", widths = c(1, 1)) +
  plot_annotation(
    title = "Permanently pedestrianized street segments in Montreal",
    caption = paste0(
      "Permanent and Temporaire à permanent projects with a known ",
      "implementation year; year is the first year of pedestrianization.\n",
      "Source: 2017 pedestrian-street catalog matched to geobase segments. ",
      "Grey: all other geobase street segments, including seasonal and undated projects."
    ),
    theme = theme(
      plot.title = element_text(size = 13, face = "bold", colour = "#1f1f1e"),
      plot.caption = element_text(size = 7.5, colour = "#6b6b68", hjust = 0)
    )
  ) &
  theme(legend.position = "right")

ggsave(out_path, fig, width = 11, height = 6.5, device = "pdf")
message("Saved ", out_path)
