# Build the pre-treatment raster maps that the location-score CNN
# (analysis/06_location_score_cnn.R) reads: a multi-band raster of the island
# at 25 m cells, and a table of segment midpoints with their raster cell.
#
# Bands (one value per 25 m cell, EPSG:32188):
#   road_local, road_collector, road_artery
#              metres of street centreline of that road group in the cell.
#              Pedestrian ways (and the other minor classes) count as local,
#              so a street reclassified as a pedestrian way after it was
#              pedestrianized looks like any local street. The build stops if
#              a pedestrianized segment (permanent or seasonal) would still
#              enter as a pedestrian way.
#   addresses  number of address points (2020 snapshot) in the cell
#   permits_construction, _transformation, _demolition, _certificate
#              building permits issued 2000-2003, by type, located by the
#              permit's coordinates (or, without them, its matched segment)
#   dist_metro distance from the cell centre to the nearest metro station (m),
#              the 65 island stations open since 1988
#   pop_density, median_income, renter_share, carfree_share
#              2006 Census values of the dissemination area (DA) covering the
#              cell centre (NA outside any DA, or where suppressed)
#   use_commercial, use_mixed, use_industrial, use_institutional, use_residential
#              use bands: buildings in the cell by their use from permits
#              issued 2000-2003 only (borough records start in different
#              years). A building is a matched address (at the address point)
#              or, without an address match, the permit's location (as for
#              the permit bands); permits with neither an address match nor
#              coordinates sit at their segment's midpoint and those of one
#              segment collapse to one building. A building takes one use, by
#              precedence mixed > commercial > industrial > institutional >
#              residential, and counts once. Labels from permit_use() in
#              data/address_helpers.R.
# The raster covers the street network plus a 1 km margin, so a 1 km window
# around any segment midpoint lies inside it.
#
# Run from the repository root, after data/clean_montreal_street_panel.R and
# data/clean_address_panel.R:
#   Rscript data/build_location_rasters.R
#
# Inputs:  data/processed/montreal_street_segments.gpkg,
#          data/processed/address_points.gpkg,
#          data/processed/permit_segment_matches.csv,
#          data/processed/permit_address_matches.csv,
#          data/processed/location_raster.tif if it exists (the previous
#            build: its first 13 bands must come out identical; skipped on a
#            fresh checkout),
#          data/raw/permis-construction.csv,
#          data/raw/metro_stations_osm.geojson,
#          data/raw/census2006_da_montreal.gpkg
# Outputs: data/processed/location_raster.tif (float32, one band per layer),
#          data/processed/segment_midpoints.csv,
#          data/processed/building_uses_2000_2003.csv (one row per building
#            in the use bands: key, x, y, use, permit count and years),
#          data/processed/address_use_counts_50m.csv (one row per address
#            point: buildings of each use within 50 m, read by
#            analysis/04_matched_es_addresses.R as balance-only covariates)

suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(data.table)
  library(stringi)
})
source(file.path("data", "address_helpers.R"))  # use_levels, permit_use, pre_treatment_buildings

# ---- Settings ----------------------------------------------------------------

raw_dir       <- file.path("data", "raw")
processed_dir <- file.path("data", "processed")
segments_path <- file.path(processed_dir, "montreal_street_segments.gpkg")
points_path   <- file.path(processed_dir, "address_points.gpkg")
seg_match_path <- file.path(processed_dir, "permit_segment_matches.csv")
permits_path  <- file.path(raw_dir, "permis-construction.csv")
metro_path    <- file.path(raw_dir, "metro_stations_osm.geojson")
census_path   <- file.path(raw_dir, "census2006_da_montreal.gpkg")
addr_match_path <- file.path(processed_dir, "permit_address_matches.csv")
buildings_path <- file.path(processed_dir, "building_uses_2000_2003.csv")
use_counts_path <- file.path(processed_dir, "address_use_counts_50m.csv")
raster_path   <- file.path(processed_dir, "location_raster.tif")
midpoint_path <- file.path(processed_dir, "segment_midpoints.csv")
crs_metric    <- 32188
cell_size     <- 25      # metres
margin        <- 1000    # metres around the street network
line_step     <- 2.5     # metres between points sampled along centrelines
pre_years     <- 2000:2003
use_radius    <- 50      # metres, the address use counts
window_half   <- 20      # cells; the CNN window is 2 x 20 cells (1 km) around a midpoint
cluster_size  <- 1000    # metres, the inference grid cluster
metro_offisland <- c("Cartier", "De la Concorde", "Montmorency")  # Laval, opened 2007
permit_types  <- c(CO = "construction", TR = "transformation", DE = "demolition",
                   CA = "certificate")
road_groups <- c(local = "local", `pedestrian way` = "local", private = "local",
                 `business place` = "local", quay = "local", planned = "local",
                 collector = "collector", `secondary artery` = "artery",
                 `principal artery` = "artery", highway = "artery")

# ---- Grid --------------------------------------------------------------------

segments <- st_read(segments_path, layer = "segments", quiet = TRUE)
stopifnot(st_crs(segments)$epsg == crs_metric)
bb <- st_bbox(segments)
ext_m <- c(floor((bb["xmin"] - margin) / cell_size) * cell_size,
           ceiling((bb["xmax"] + margin) / cell_size) * cell_size,
           floor((bb["ymin"] - margin) / cell_size) * cell_size,
           ceiling((bb["ymax"] + margin) / cell_size) * cell_size)
grid <- rast(ext = ext(unname(ext_m)), resolution = cell_size, crs = paste0("EPSG:", crs_metric))
cat(sprintf("Grid: %d rows x %d cols at %g m\n", nrow(grid), ncol(grid), cell_size))

count_layer <- function(xy, w = rep(1, nrow(xy))) {
  cell <- cellFromXY(grid, xy)
  stopifnot(!anyNA(cell))
  v <- numeric(ncell(grid))
  agg <- rowsum(w, cell)
  v[as.integer(rownames(agg))] <- agg[, 1]
  v
}

# ---- Road network ------------------------------------------------------------

# Current class, with pedestrian ways relabelled local (see the header).
segments$road_group <- unname(road_groups[segments$road_class])
stopifnot(!anyNA(segments$road_group))
pedestrianized <- segments$ever_treated == 1 | segments$seasonal_segment == 1
cat(sprintf("Pedestrianized segments currently classed as pedestrian way: %d of %d (recoded to local)\n",
            sum(pedestrianized & segments$road_class == "pedestrian way"), sum(pedestrianized)))
# Only the three groups are rasterized, so a pedestrian way can enter only if
# the mapping above stops sending it to local.
leaked <- pedestrianized & (segments$road_group == "pedestrian way" |
                              (segments$road_class == "pedestrian way" & segments$road_group != "local"))
if (any(leaked) || road_groups[["pedestrian way"]] != "local") {
  stop("A pedestrianized segment would enter the raster as a pedestrian way")
}

lines <- st_geometry(segments)
stopifnot(all(st_geometry_type(lines) == "LINESTRING"))
seg_len <- as.numeric(st_length(lines))
samples <- st_line_sample(lines, density = 1 / line_step)
samp_xy <- st_coordinates(samples)
samp_seg <- samp_xy[, "L1"]
samp_xy <- samp_xy[, c("X", "Y")]
# Each sampled point stands for its segment's length divided by its sample
# count; segments shorter than line_step get their midpoint (below).
mid_xy <- st_coordinates(st_line_sample(lines, sample = 0.5))[, c("X", "Y")]
stopifnot(nrow(mid_xy) == nrow(segments))
n_samp <- tabulate(samp_seg, nbins = nrow(segments))
short <- which(n_samp == 0)
samp_xy <- rbind(samp_xy, mid_xy[short, , drop = FALSE])
samp_seg <- c(samp_seg, short)
n_samp[short] <- 1L
samp_len <- seg_len[samp_seg] / n_samp[samp_seg]
samp_group <- segments$road_group[samp_seg]
road <- lapply(c("local", "collector", "artery"), function(g) {
  i <- samp_group == g
  count_layer(samp_xy[i, , drop = FALSE], samp_len[i])
})
names(road) <- paste0("road_", c("local", "collector", "artery"))
stopifnot(abs(sum(unlist(road)) / sum(seg_len) - 1) < 1e-6)

# ---- Addresses and permits ---------------------------------------------------

pts <- st_read(points_path, layer = "address_points", quiet = TRUE)
addresses <- count_layer(st_coordinates(pts))

permits <- fread(permits_path, select = c("no_demande", "date_emission", "code_type_base_demande",
                                          "loc_x", "loc_y"), colClasses = c(no_demande = "character"))
permits <- permits[as.integer(substr(date_emission, 1, 4)) %in% pre_years &
                     code_type_base_demande %in% names(permit_types)]
# Without coordinates, a permit is placed at its matched segment's midpoint.
seg_match <- fread(seg_match_path, select = c("no_demande", "ID_TRC"),
                   colClasses = c(no_demande = "character", ID_TRC = "character"))
permits <- seg_match[!duplicated(no_demande)][permits, on = "no_demande"]
no_xy <- is.na(permits$loc_x) | is.na(permits$loc_y)
j <- match(permits$ID_TRC[no_xy], segments$ID_TRC)
permits[no_xy, `:=`(loc_x = mid_xy[j, "X"], loc_y = mid_xy[j, "Y"])]
inside <- !is.na(permits$loc_x) & !is.na(cellFromXY(grid, cbind(permits$loc_x, permits$loc_y)))
cat(sprintf("Permits %d-%d: %d; located by coordinates %d, by matched segment %d, dropped (no location or off the grid) %d\n",
            min(pre_years), max(pre_years), nrow(permits), sum(!no_xy & inside),
            sum(no_xy & inside), sum(!inside)))
permits <- permits[inside]
permit_layers <- lapply(names(permit_types), function(t) {
  p <- permits[code_type_base_demande == t]
  count_layer(cbind(p$loc_x, p$loc_y))
})
names(permit_layers) <- paste0("permits_", permit_types)

# ---- Use bands ---------------------------------------------------------------

# Permit labels follow the spec's mapping (issue #7), checked on the raw values.
stopifnot(identical(
  permit_use(c("Résidentiel - Mixte", "commercial - habitation", "Commercial", "COMMERCE DE DÉTAIL",
               "SERVICE", "Services publics", "INDUSTRIE", "Gouvernemental",
               "Équi.Colle. et Institutionnels", "Communautaire", "public et institutionnel",
               "HABITATION", "Résidentiel", "Résidentiel", "Industriel", "Résidentiel",
               "Non", "Usage Multiple", "", NA),
             c("", "", "", "", "", "", "", "", "", "", "", "", "", "Mixte", "Mixte", "Édifice à bureau",
               "Catégorisé", "", "", NA)),
  c("mixed", "mixed", "commercial", "commercial", "commercial", "institutional", "industrial",
    "institutional", "institutional", "institutional", "institutional", "residential",
    "residential", "mixed", "mixed", "commercial", NA, NA, NA, NA)))

pre_bld <- pre_treatment_buildings(permits_path, addr_match_path, points_path, seg_match_path,
                                   segments, mid_xy, years = pre_years)
bld <- pre_bld$buildings
bld_inside <- !is.na(bld$x) & !is.na(cellFromXY(grid, cbind(bld$x, bld$y)))
cat(sprintf("Buildings with a use from %d-%d permits: %d (at an address %d, at a permit location %d); dropped (no location or off the grid) %d\n",
            min(pre_years), max(pre_years), nrow(bld), sum(bld$by_address & bld_inside),
            sum(!bld$by_address & bld_inside), sum(!bld_inside)))
bld <- bld[bld_inside]
print(table(factor(bld$use, levels = use_levels)))
use_bands <- use_levels[c(2, 1, 3, 4, 5)]  # band order: commercial first, then mixed
use_layers <- lapply(use_bands, function(u) {
  b <- bld[use == u]
  count_layer(cbind(b$x, b$y))
})
names(use_layers) <- paste0("use_", use_bands)
# Only 2000-2003 permits contribute: checked on the issue dates as read, of
# the permits behind the buildings kept.
contrib <- pre_bld$permits[building %in% bld$building]
issued <- as.IDate(contrib$date_emission)
stopifnot(!anyNA(issued), all(issued >= as.IDate(sprintf("%d-01-01", min(pre_years)))),
          all(issued <= as.IDate(sprintf("%d-12-31", max(pre_years)))),
          identical(contrib[, .N, keyby = building]$N, bld[order(building), n_permits]))
fwrite(bld, buildings_path)

# Buildings of each use within 50 m of each address point (balance-only
# covariates of analysis/04_matched_es_addresses.R).
bld_sf <- st_as_sf(bld, coords = c("x", "y"), crs = crs_metric)
use_counts <- data.table(ID_ADRESSE = pts$ID_ADRESSE)
for (u in use_bands) {
  use_counts[, (paste0("use_", u, "_50m")) :=
               lengths(st_is_within_distance(pts, bld_sf[bld_sf$use == u, ], dist = use_radius))]
}
stopifnot(!anyDuplicated(use_counts$ID_ADRESSE), !anyNA(use_counts))
fwrite(use_counts, use_counts_path)

# ---- Metro -------------------------------------------------------------------

metro <- st_read(metro_path, quiet = TRUE)
metro <- metro[metro$operator == "Société de transport de Montréal" & !metro$name %in% metro_offisland, ] |>
  st_transform(crs_metric)
stopifnot(nrow(metro) == 65)
station_cells <- rep(NA_real_, ncell(grid))
station_cells[cellFromXY(grid, st_coordinates(metro))] <- 1
dist_metro <- values(distance(setValues(grid, station_cells)))[, 1]

# ---- Census ------------------------------------------------------------------

census <- st_read(census_path, quiet = TRUE) |> st_transform(crs_metric)
census$median_hh_income[census$median_hh_income %in% 0] <- NA  # suppressed, see data/README.md
census$pop_density <- census$pop / census$area_sq_km
census$renter_share <- census$rented / census$dwellings_tenure
census$carfree_share <- (census$transit + census$walked + census$bicycle) / census$commuters
census$median_income <- census$median_hh_income
census_vars <- c("pop_density", "median_income", "renter_share", "carfree_share")
for (v in census_vars) census[[v]][!is.finite(census[[v]])] <- NA
census_layers <- lapply(census_vars, function(v) values(rasterize(vect(census), grid, field = v))[, 1])
names(census_layers) <- census_vars

# ---- Write -------------------------------------------------------------------

layers <- c(road, list(addresses = addresses), permit_layers, list(dist_metro = dist_metro),
            census_layers, use_layers)
r <- rast(lapply(layers, function(v) setValues(grid, v)))
names(r) <- names(layers)

# The five use bands are appended; each classified building counts once, in
# one band.
stopifnot(nlyr(r) == 18, identical(names(r)[14:18], paste0("use_", use_bands)))
stopifnot(!anyDuplicated(bld$building), all(bld$use %in% use_levels),
          sum(unlist(use_layers)) == nrow(bld),
          all(sapply(use_levels, function(u) sum(use_layers[[paste0("use_", u)]]) == sum(bld$use == u))))
# The first 13 bands must not change: compare with the raster on disk (the
# previous build), read into memory before it is overwritten.
if (file.exists(raster_path)) {
  prev <- rast(raster_path)[[1:13]]
  prev <- list(names = names(prev), geom = rast(prev), values = values(prev))
} else {
  prev <- NULL
  cat("No previous location_raster.tif: skipping the check that the first 13 bands are unchanged\n")
}
writeRaster(r, raster_path, overwrite = TRUE, datatype = "FLT4S", gdal = c("COMPRESS=DEFLATE"))
if (!is.null(prev)) {
  new <- rast(raster_path)[[1:13]]
  stopifnot(identical(prev$names, names(new)), compareGeom(prev$geom, new),
            identical(prev$values, values(new)))
  cat("First 13 bands identical to the previous location_raster.tif\n")
}
cat("\nBand summaries:\n")
print(global(r, c("mean", "max"), na.rm = TRUE), digits = 3)

# Segment midpoints and their raster cell (1-based row and column, row 1 at
# the top). The 1 km grid cluster is the one used for inference in
# analysis/04_matched_es_addresses.R, here from the midpoint.
mid <- data.table(
  ID_TRC = segments$ID_TRC,
  borough = ifelse(segments$ARR_GCH != "N/A", segments$ARR_GCH, segments$ARR_DRT),
  x = round(mid_xy[, "X"], 1), y = round(mid_xy[, "Y"], 1),
  row = rowFromY(grid, mid_xy[, "Y"]), col = colFromX(grid, mid_xy[, "X"]),
  grid = paste(floor(mid_xy[, "X"] / cluster_size), floor(mid_xy[, "Y"] / cluster_size), sep = "_"),
  ever_treated = segments$ever_treated, seasonal_segment = segments$seasonal_segment,
  dist_to_treated_m = segments$dist_to_treated_m, dist_to_seasonal_m = segments$dist_to_seasonal_m
)
# The CNN window around every midpoint lies inside the grid.
stopifnot(!anyNA(mid$row), !anyNA(mid$col), min(mid$row) > window_half, min(mid$col) > window_half,
          max(mid$row) <= nrow(grid) - window_half, max(mid$col) <= ncol(grid) - window_half)
fwrite(mid, midpoint_path)
message("Saved ", raster_path, ", ", midpoint_path, ", ", buildings_path, " and ", use_counts_path)
