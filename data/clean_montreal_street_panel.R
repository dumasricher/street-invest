# Build a yearly street-segment panel of pedestrianization treatment for
# Montreal from the City's open-data geobase (street centreline segments) and
# the 2017 pedestrian-street project catalog, with yearly counts of building
# permits by type (see "Building permits matched to segments" below).
#
# The project catalog has one POINT per project plus the street name, the two
# limit (cross) streets, and the project length. Each project is matched to
# geobase segments by:
#   1. keeping geobase segments near the project point whose normalized
#      street name equals the project street name;
#   2. merging them into one street axis and locating where each limit street
#      meets that axis;
#   3. cutting the axis between the two limits and keeping segments that lie
#      mostly inside that piece.
# When a limit street cannot be found, a fallback keeps the named-street
# segments within half the project length of the project point. Every project
# is reported with its method and a length check against LONGUEUR_TRONCON.
#
# Run from the repository root:  Rscript data/clean_montreal_street_panel.R

suppressPackageStartupMessages({
  library(sf)
  library(lwgeom)
  library(dplyr)
  library(tidyr)
  library(stringi)
})

# ---- Settings ----------------------------------------------------------------

raw_dir       <- file.path("data", "raw")
processed_dir <- file.path("data", "processed")
manual_path   <- file.path("data", "pedestrianization_manual_mappings.csv")

panel_years   <- 2000:2017   # the project catalog was last updated in June 2017
crs_metric    <- 32188       # NAD83 / MTM zone 8 (metres)
search_radius <- 1000        # metres around a project point to look for streets
axis_tol      <- 5           # metres; buffer around the cut street piece
min_share     <- 0.5         # share of a segment's length inside the piece
max_limit_gap <- 60          # metres; a limit street farther than this from
                             # the axis is treated as not found
length_ratio_bounds <- c(0.5, 2)

# Building permits (construction, transformation, demolition). The file is
# about 190 MB and updated weekly, so it is downloaded rather than committed.
permits_url <- paste0(
  "https://donnees.montreal.ca/dataset/d90eaf1b-2de8-43f0-923a-27a620ecdf41/",
  "resource/5232a72d-235a-48eb-ae20-bb9d501300ad/download/permis-construction.csv"
)
permit_types <- c(CO = "construction", TR = "transformation",
                  DE = "demolition", CA = "certificate")
permit_named_radius <- 150  # metres; spatial fallback to a same-name segment
permit_any_radius   <- 100  # metres; spatial fallback to any segment
permit_civic_gap    <- 100  # civic numbers; range-gap fallback without coordinates

# Matching covariates (inputs from data/fetch_matching_covariates.R).
metro_path    <- file.path(raw_dir, "metro_stations_osm.geojson")
census_path   <- file.path(raw_dir, "census2006_da_montreal.gpkg")
covariate_radius <- 500     # metres around the segment centroid, for
                            # intersection density and census averages
metro_offisland  <- c("Cartier", "De la Concorde", "Montmorency")  # Laval, opened 2007

treated_modes  <- c("Permanent", "Temporaire à permanent")
seasonal_modes <- c("Temporaire", "Temporaire saisonnière")

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Helpers -----------------------------------------------------------------

# Normalize a street name to a matching key: drop accents, parentheses, street
# types, particles, trailing directions and ordinal suffixes, then keep only
# letters and digits. Applied identically to both sources.
street_key <- function(x) {
  x <- ifelse(is.na(x), "", as.character(x))
  x <- stri_trans_general(tolower(x), "Latin-ASCII")
  x <- gsub("[’`]", "'", x)
  x <- gsub("\\([^)]*\\)", " ", x)
  x <- gsub("\\bst\\b\\.?-?", "saint-", x)
  x <- gsub("\\bste\\b\\.?-?", "sainte-", x)
  x <- gsub(paste0(
    "\\b(rue|ruelle|av|ave|avenue|boul|boulevard|bd|ch|chemin|place|pl|",
    "terrasse|promenade|allee|voie|passage|cours|carre|square|parc|cote)\\b\\.?"
  ), " ", x)
  x <- gsub("\\b(de la|de l|du|des|de|d|l|le|la|les)\\b'?", " ", x)
  x <- gsub("\\s(est|ouest|nord|sud|e|o|n|s)\\s*$", " ", x)
  x <- gsub("(\\d+)\\s*(e|eme|ieme|er|re)\\b", "\\1", x)
  gsub("[^a-z0-9]", "", x)
}

# Address-matching key. Same as street_key, but names that are only a street
# type word ("avenue du Parc", "place Côte") keep that word instead of
# becoming empty.
address_key <- function(x) {
  k <- street_key(x)
  bare <- gsub("[^a-z0-9]", "", gsub("\\b(de la|de l|du|des|de|d|l|le|la|les)\\b'?", " ",
                                     stri_trans_general(tolower(x), "Latin-ASCII")))
  ifelse(nzchar(k), k, bare)
}

# Borough names differ in spacing and dashes between sources.
place_key <- function(x) gsub("[^a-z]", "", stri_trans_general(tolower(x), "Latin-ASCII"))

# Split a TOPONYME that lists several streets ("Monsabré et Lacordaire, ...").
split_toponyme <- function(x) {
  x <- gsub("\\([^)]*\\)", " ", x)
  parts <- trimws(strsplit(x, "\\s+et\\s+|[,\n]+", perl = TRUE)[[1]])
  parts[nzchar(parts)]
}

first_year <- function(x) {
  m <- regmatches(x, regexpr("[0-9]{4}", x))
  if (length(m) == 0) NA_integer_ else as.integer(m)
}

# Share of each segment's length that lies inside `zone` (a polygon).
share_inside <- function(segments, zone) {
  lens <- rep(0, nrow(segments))
  hit <- lengths(st_intersects(st_geometry(segments), zone)) > 0
  if (any(hit)) {
    lens[hit] <- vapply(which(hit), function(i) {
      as.numeric(sum(st_length(st_intersection(st_geometry(segments)[i], zone))))
    }, numeric(1))
  }
  lens / segments$segment_length_m
}

# Segments in `near` whose name matches `name`: exact key first, then a
# one-character fuzzy match for longer names (e.g. Kimberly / Kimberley).
find_named <- function(near, name) {
  k <- street_key(name)
  if (!nzchar(k)) return(near[0, ])
  hit <- near$name_key == k
  if (!any(hit) && nchar(k) >= 6 && nrow(near) > 0) {
    keys <- unique(near$name_key[nzchar(near$name_key)])
    d <- adist(k, keys)[1, ]
    if (min(d) <= 1) hit <- near$name_key == keys[which.min(d)]
  }
  near[hit, ]
}

xy <- function(g) st_coordinates(g)[1, c("X", "Y")]

# Match one street name of one project. Returns a data frame of matched
# segment ids with the method used, or NULL.
match_street <- function(project, name, gb) {
  pt <- st_geometry(project)
  radius <- max(search_radius, project$LONGUEUR_TRONCON)
  near <- gb[st_is_within_distance(gb, pt, dist = radius, sparse = FALSE)[, 1], ]

  street <- find_named(near, name)
  if (nrow(street) == 0) return(NULL)
  street_u <- st_union(st_geometry(street))

  # Where a limit street meets the named street: the crossing nearest the
  # project point, or the nearest approach within max_limit_gap metres.
  limit_point <- function(limit_name) {
    if (street_key(limit_name) == street_key(name)) return(NULL)
    lim <- find_named(near, limit_name)
    if (nrow(lim) == 0) return(NULL)
    lim_u <- st_union(st_geometry(lim))
    x <- st_intersection(street_u, lim_u)
    if (length(x) > 0 && !all(st_is_empty(x))) {
      cr <- unique(st_coordinates(x)[, c("X", "Y"), drop = FALSE])
      pts <- st_sfc(lapply(seq_len(nrow(cr)), function(i) st_point(cr[i, ])),
                    crs = st_crs(gb))
      return(pts[which.min(as.numeric(st_distance(pts, pt)))])
    }
    link <- st_nearest_points(street_u, lim_u)
    if (as.numeric(st_length(link)) > max_limit_gap) return(NULL)
    st_cast(link, "POINT")[1]
  }
  p1 <- limit_point(project$LIMITES_1)
  p2 <- limit_point(project$LIMITES_2)

  # The catalog point sits mid-project, so with one limit the other end is
  # approximated by reflecting the found limit through the point.
  method <- "limits"
  if (is.null(p1) != is.null(p2)) {
    p_found <- if (is.null(p1)) p2 else p1
    if (as.numeric(st_distance(p_found, pt)) > 10) {
      p1 <- p_found
      p2 <- st_sfc(st_point(2 * xy(pt) - xy(p_found)), crs = st_crs(gb))
      method <- "one_limit"
    }
  }

  point_pos <- NA_real_
  keep <- rep(FALSE, nrow(street))
  if (!is.null(p1) && !is.null(p2)) {
    a <- xy(p1); b <- xy(p2); ab <- b - a; D <- sqrt(sum(ab^2))
    if (D > 10) {
      # Keep segments whose midpoint projects strictly between the limits
      # and lies within 40 m of the line joining them.
      mids <- st_coordinates(st_line_interpolate(st_geometry(street), 0.5,
                                                 normalized = TRUE))[, c("X", "Y"), drop = FALSE]
      rel <- sweep(mids, 2, a)
      t <- as.numeric(rel %*% ab) / D^2
      perp <- abs(rel[, 1] * ab[2] - rel[, 2] * ab[1]) / D
      keep <- t > 0 & t < 1 & perp <= 40
      if (method == "limits") {
        point_pos <- sum((xy(pt) - a) * ab) / D^2
        # Limits that do not bracket the project point are unreliable.
        if (point_pos < -0.1 || point_pos > 1.1) keep[] <- FALSE
      }
    }
  }

  # A project can cover only part of the block between its limits. When the
  # match is much longer than the catalog length, keep the segments that lie
  # mostly within half the project length of the project point.
  matched_len <- sum(street$segment_length_m[keep])
  if (sum(keep) > 1 && matched_len > 2 * project$LONGUEUR_TRONCON) {
    zone <- st_buffer(pt, max(project$LONGUEUR_TRONCON / 2, 25) + axis_tol)
    trimmed <- keep & share_inside(street, zone) >= min_share
    if (any(trimmed)) {
      keep <- trimmed
      method <- paste0(method, "+trimmed")
    }
  }

  if (!any(keep)) {
    method <- "radius"
    zone <- st_buffer(pt, max(project$LONGUEUR_TRONCON / 2, 25) + axis_tol)
    keep <- share_inside(street, zone) >= min_share
  }
  if (!any(keep)) {
    # Very short projects can sit inside a single long segment.
    keep <- seq_len(nrow(street)) == st_nearest_feature(pt, street)
    method <- paste0(method, "+nearest")
  }
  data.frame(
    ID_TRC = street$ID_TRC[keep],
    method = method,
    street_name = name,
    point_position = round(point_pos, 2),
    stringsAsFactors = FALSE
  )
}

# ---- Load data ---------------------------------------------------------------

geobase_path <- file.path(raw_dir, "geobase.json")
ped_path     <- file.path(raw_dir, "projetpietonnisation2017.geojson")
permits_path <- file.path(raw_dir, "permis-construction.csv")
stopifnot(file.exists(geobase_path), file.exists(ped_path))

gb <- st_read(geobase_path, quiet = TRUE) |>
  st_transform(crs_metric) |>
  mutate(
    ID_TRC = as.character(ID_TRC),
    name_key = street_key(NOM_VOIE),
    segment_length_m = as.numeric(st_length(geometry))
  )
stopifnot(!anyDuplicated(gb$ID_TRC))

ped <- st_read(ped_path, quiet = TRUE) |>
  st_transform(crs_metric) |>
  mutate(
    year_first = vapply(ANNEE_IMPLANTATION_1, first_year, integer(1)),
    year_second = vapply(ANNEE_IMPLANTATION_2, first_year, integer(1)),
    # Year the project became permanent: the second year for projects that
    # started as temporary, otherwise the first year.
    year_permanent = case_when(
      MODE_IMPLANTATION == "Temporaire à permanent" ~ year_second,
      MODE_IMPLANTATION == "Permanent" ~ year_first,
      TRUE ~ NA_integer_
    ),
    project_group = case_when(
      MODE_IMPLANTATION %in% treated_modes ~ "treated",
      MODE_IMPLANTATION %in% seasonal_modes ~ "seasonal",
      TRUE ~ "other"
    )
  )

# ---- Match every project (treated and seasonal) ------------------------------

matches <- list()
for (i in seq_len(nrow(ped))) {
  project <- ped[i, ]
  names_i <- split_toponyme(project$TOPONYME)
  res <- lapply(names_i, function(nm) match_street(project, nm, gb))
  res <- bind_rows(res)
  if (nrow(res) > 0) {
    res$ID_PROJET <- project$ID_PROJET
    matches[[length(matches) + 1]] <- res
  }
}
auto_crosswalk <- bind_rows(matches) |>
  distinct(ID_PROJET, ID_TRC, .keep_all = TRUE)

# Manual mappings override automatic matches for the listed projects.
if (file.exists(manual_path)) {
  manual <- read.csv(manual_path, stringsAsFactors = FALSE, colClasses = "character")
  if (!all(c("ID_PROJET", "matched_segment_ids") %in% names(manual))) {
    stop(manual_path, " must contain ID_PROJET and matched_segment_ids")
  }
  manual <- manual[nzchar(trimws(manual$matched_segment_ids)), ]
  manual_cw <- manual |>
    mutate(ID_TRC = strsplit(matched_segment_ids, ";", fixed = TRUE)) |>
    select(ID_PROJET, ID_TRC) |>
    unnest(ID_TRC) |>
    mutate(ID_TRC = trimws(ID_TRC), method = "manual",
           street_name = NA_character_, point_position = NA_real_)
  unknown <- setdiff(manual_cw$ID_TRC, gb$ID_TRC)
  if (length(unknown) > 0) {
    warning("Manual mappings reference ID_TRC not in the geobase: ",
            paste(unknown, collapse = ", "))
  }
  auto_crosswalk <- auto_crosswalk |>
    filter(!ID_PROJET %in% manual_cw$ID_PROJET) |>
    bind_rows(manual_cw)
}

crosswalk <- auto_crosswalk |>
  left_join(
    st_drop_geometry(ped) |>
      select(ID_PROJET, NOM_PROJET, MODE_IMPLANTATION, project_group,
             TYPE_REPARTAGE, year_first, year_permanent),
    by = "ID_PROJET"
  ) |>
  left_join(st_drop_geometry(gb) |> select(ID_TRC, ODONYME, segment_length_m),
            by = "ID_TRC") |>
  arrange(ID_PROJET, ID_TRC)

# ---- Project-level match report ----------------------------------------------

report <- st_drop_geometry(ped) |>
  select(ID_PROJET, NOM_PROJET, MODE_IMPLANTATION, project_group, TOPONYME,
         LIMITES_1, LIMITES_2, ANNEE_IMPLANTATION_1, ANNEE_IMPLANTATION_2,
         year_first, year_permanent, LONGUEUR_TRONCON) |>
  left_join(
    crosswalk |>
      group_by(ID_PROJET) |>
      summarise(
        matched_segment_count = n(),
        matched_length_m = round(sum(segment_length_m), 1),
        method = paste(sort(unique(method)), collapse = ";"),
        point_position = first(na.omit(point_position)),
        matched_segment_ids = paste(ID_TRC, collapse = ";"),
        .groups = "drop"
      ),
    by = "ID_PROJET"
  ) |>
  mutate(
    matched_segment_count = coalesce(matched_segment_count, 0L),
    length_ratio = round(matched_length_m / LONGUEUR_TRONCON, 2),
    # A ratio above the bound is expected when a short project sits inside one
    # longer segment, so it is flagged only for multi-segment matches.
    needs_review = matched_segment_count == 0 |
      is.na(length_ratio) |
      length_ratio < length_ratio_bounds[1] |
      (length_ratio > length_ratio_bounds[2] & matched_segment_count > 1) |
      grepl("radius|nearest|one_limit", method),
    pedestrian_x = st_coordinates(ped)[, "X"],
    pedestrian_y = st_coordinates(ped)[, "Y"]
  )

write.csv(crosswalk, file.path(processed_dir, "pedestrianization_segment_crosswalk.csv"),
          row.names = FALSE)
write.csv(report, file.path(processed_dir, "pedestrianization_project_matches.csv"),
          row.names = FALSE)
write.csv(
  report |> filter(needs_review, project_group == "treated"),
  file.path(processed_dir, "pedestrianization_manual_review.csv"),
  row.names = FALSE
)

# ---- Segment-level treatment -------------------------------------------------

treated_cw <- crosswalk |> filter(project_group == "treated")

segment_treatment <- treated_cw |>
  group_by(ID_TRC) |>
  summarise(
    treatment_year = suppressWarnings(min(year_first, na.rm = TRUE)),
    permanent_year = suppressWarnings(min(year_permanent, na.rm = TRUE)),
    treatment_projects = paste(sort(unique(ID_PROJET)), collapse = ";"),
    full_pedestrianization = as.integer(any(grepl("^1\\.", TYPE_REPARTAGE))),
    .groups = "drop"
  ) |>
  mutate(
    treatment_year = ifelse(is.finite(treatment_year), treatment_year, NA_integer_),
    permanent_year = ifelse(is.finite(permanent_year), permanent_year, NA_integer_)
  )

# Seasonal / temporary closures. "2006…" in the catalog means recurring every
# summer since 2006, so a segment is seasonally pedestrianized from its first
# year onward.
segment_seasonal <- crosswalk |>
  filter(project_group == "seasonal") |>
  group_by(ID_TRC) |>
  summarise(
    seasonal_year = suppressWarnings(min(year_first, na.rm = TRUE)),
    seasonal_projects = paste(sort(unique(ID_PROJET)), collapse = ";"),
    .groups = "drop"
  ) |>
  mutate(seasonal_year = ifelse(is.finite(seasonal_year), seasonal_year, NA_integer_))

segments <- gb |>
  select(ID_TRC, ODONYME, TYP_VOIE, NOM_VOIE, DIR_VOIE, ARR_GCH, ARR_DRT,
         CLASSE, segment_length_m) |>
  left_join(segment_treatment, by = "ID_TRC") |>
  left_join(segment_seasonal, by = "ID_TRC") |>
  mutate(
    ever_treated = as.integer(ID_TRC %in% segment_treatment$ID_TRC),
    treatment_year_missing = as.integer(ever_treated == 1 & is.na(treatment_year)),
    seasonal_segment = as.integer(ID_TRC %in% segment_seasonal$ID_TRC),
    seasonal_year_missing = as.integer(seasonal_segment == 1 & is.na(seasonal_year))
  )

# Distance to the nearest ever-treated segment (spillover rings).
treated_geom <- st_geometry(segments)[segments$ever_treated == 1]
nearest <- st_nearest_feature(segments, treated_geom)
segments$dist_to_treated_m <- round(as.numeric(
  st_distance(st_geometry(segments), treated_geom[nearest], by_element = TRUE)
), 1)
segments$nearest_treated_id <- segments$ID_TRC[segments$ever_treated == 1][nearest]
segments$nearest_treated_year <- segments$treatment_year[segments$ever_treated == 1][nearest]

# Distance to the nearest seasonal segment.
seasonal_geom <- st_geometry(segments)[segments$seasonal_segment == 1]
nearest_s <- st_nearest_feature(segments, seasonal_geom)
segments$dist_to_seasonal_m <- round(as.numeric(
  st_distance(st_geometry(segments), seasonal_geom[nearest_s], by_element = TRUE)
), 1)

centroids <- st_transform(st_point_on_surface(st_geometry(segments)), 4326)
segments$centroid_lon <- st_coordinates(centroids)[, "X"]
segments$centroid_lat <- st_coordinates(centroids)[, "Y"]

# ---- Matching covariates -----------------------------------------------------

# Fixed segment attributes for matching treated and control segments. All are
# measured before 2004 (the first treatment cohort), except road class, which
# is the current geobase class. See data/README.md.
stopifnot(file.exists(metro_path), file.exists(census_path))

# Road class (the width proxy) as a label and an ordered hierarchy; classes
# 1-4 and 9 (pedestrian ways, business places, quays, private, planned
# streets) have no rank.
road_classes <- c("local", "pedestrian way", "business place", "quay", "private",
                  "collector", "secondary artery", "principal artery", "highway",
                  "planned")
segments$road_class <- road_classes[segments$CLASSE + 1]
segments$road_rank <- c(1L, NA, NA, NA, NA, 2L, 3L, 4L, 5L, NA)[segments$CLASSE + 1]

cent_m <- st_point_on_surface(st_geometry(segments))

# Distance to the nearest STM metro station. The island network has been
# unchanged since 1988; the three Laval stations (2007) and the REM are left out.
metro <- st_read(metro_path, quiet = TRUE) |>
  filter(operator == "Société de transport de Montréal", !name %in% metro_offisland) |>
  st_transform(crs_metric)
stopifnot(nrow(metro) == 65)
segments$dist_metro_m <- round(as.numeric(
  st_distance(st_geometry(segments), st_geometry(metro)[st_nearest_feature(segments, metro)],
              by_element = TRUE)
), 1)

# Intersection density: geobase nodes where three or more segments meet
# (segment endpoints coincide exactly at junctions), per km2 within
# covariate_radius of the segment centroid.
ends <- rbind(st_coordinates(st_startpoint(segments)), st_coordinates(st_endpoint(segments)))
node_key <- paste(round(ends[, "X"], 1), round(ends[, "Y"], 1))
node_degree <- table(node_key)
junctions <- ends[match(names(node_degree)[node_degree >= 3], node_key), c("X", "Y"), drop = FALSE]
junctions <- st_as_sf(as.data.frame(junctions), coords = c("X", "Y"), crs = crs_metric)
segments$intersections_per_km2 <- round(
  lengths(st_is_within_distance(cent_m, junctions, dist = covariate_radius)) /
    (pi * (covariate_radius / 1000)^2), 1)

# 2006 Census, area-weighted over the dissemination areas (DA) that overlap a
# covariate_radius circle around the segment centroid. Counts are apportioned
# by the share of each DA's area inside the circle (uniform density within a
# DA). Median household income is the household-weighted mean of DA medians.
# A DA with a suppressed value is left out of that variable only.
census <- st_read(census_path, quiet = TRUE) |>
  st_transform(crs_metric) |>
  # Suppressed incomes come through as 0 for small DAs (35 in 2006).
  mutate(da_area = as.numeric(st_area(geom)),
         median_hh_income = na_if(median_hh_income, 0))
circles <- st_sf(seg = seq_len(nrow(segments)), geometry = st_buffer(cent_m, covariate_radius))
pieces <- suppressWarnings(st_intersection(circles, census))
pw <- st_drop_geometry(pieces) |>
  mutate(w = as.numeric(st_area(pieces)) / da_area, piece_km2 = as.numeric(st_area(pieces)) / 1e6)
wsum <- function(x, w) sum(x * w, na.rm = TRUE)
wshare <- function(num, den, w) {
  ok <- !is.na(num) & !is.na(den)
  if (sum(den[ok] * w[ok]) > 0) sum(num[ok] * w[ok]) / sum(den[ok] * w[ok]) else NA_real_
}
census_seg <- pw |>
  group_by(seg) |>
  summarise(
    pop_density_2006 = wsum(pop, w) / sum(piece_km2[!is.na(pop)]),
    median_hh_income_2006 = wshare(median_hh_income * dwellings_tenure, dwellings_tenure, w),
    renter_share_2006 = wshare(rented, dwellings_tenure, w),
    carfree_commute_share_2006 = wshare(transit + walked + bicycle, commuters, w),
    .groups = "drop"
  )
idx <- match(seq_len(nrow(segments)), census_seg$seg)
segments$pop_density_2006 <- round(census_seg$pop_density_2006[idx])
segments$median_hh_income_2006 <- round(census_seg$median_hh_income_2006[idx])
segments$renter_share_2006 <- round(census_seg$renter_share_2006[idx], 3)
segments$carfree_commute_share_2006 <- round(census_seg$carfree_commute_share_2006[idx], 3)

cov_cols <- c("dist_metro_m", "intersections_per_km2", "pop_density_2006",
              "median_hh_income_2006", "renter_share_2006", "carfree_commute_share_2006")
message("Matching covariates (median; NA count):")
print(sapply(st_drop_geometry(segments)[cov_cols],
             function(x) c(median = median(x, na.rm = TRUE), n_na = sum(is.na(x)))))

segments_path <- file.path(processed_dir, "montreal_street_segments.gpkg")
st_write(segments, segments_path, layer = "segments", delete_dsn = TRUE, quiet = TRUE)

# ---- Building permits matched to segments ------------------------------------
#
# Each permit has a civic address ("4573 A rue Clark") and, for 97% of them,
# coordinates. Geobase segments carry civic number ranges for each side, so a
# permit is matched to the segment of the same street, in the same borough,
# whose range on either side contains the civic number:
#   address      the number lies inside a side's range. Ties (both sides,
#                overlapping ranges, missing Est/Ouest) are broken by direction,
#                number parity, street type, then distance to the permit point.
#   named_near   no range matches: nearest same-name segment within
#                permit_named_radius metres of the permit point.
#   nearest      nearest segment of any name within permit_any_radius metres.
#   address_gap  no coordinates: the same-street range nearest the number,
#                if it is within permit_civic_gap numbers.
# Permit coordinates are lot centroids, so address matches on large lots can
# lie a few hundred metres from the point; dist_to_permit_m reports it.

lfs_pointer <- file.exists(permits_path) &&
  startsWith(readLines(permits_path, n = 1, warn = FALSE), "version https://git-lfs")
if (lfs_pointer) stop(permits_path, " is a Git LFS pointer: run `git lfs pull`.")
if (!file.exists(permits_path)) {
  message("Downloading building permits to ", permits_path)
  options(timeout = max(1800, getOption("timeout")))
  download.file(permits_url, permits_path, mode = "wb")
}

street_types <- unique(stri_trans_general(tolower(gb$TYP_VOIE), "Latin-ASCII"))
street_types <- street_types[!is.na(street_types)]
type_rx <- paste(street_types, collapse = "|")

permits <- read.csv(permits_path, encoding = "UTF-8", stringsAsFactors = FALSE,
                    colClasses = c(no_demande = "character", id_permis = "character")) |>
  transmute(
    no_demande, id_permis, date_emission,
    year = as.integer(substr(date_emission, 1, 4)),
    permit_type = code_type_base_demande, arrondissement, emplacement,
    longitude, latitude,
    civic = suppressWarnings(as.integer(sub("^\\s*(\\d+).*$", "\\1", emplacement))),
    # Drop the civic number and a one-letter suffix ("4573 A rue Clark").
    street = trimws(sub("^\\s*\\d+\\s*([A-Za-z](\\s|$))?\\s*", "", emplacement)),
    street_ascii = stri_trans_general(tolower(street), "Latin-ASCII"),
    dir = stri_trans_totitle(stri_extract_last_regex(
      street, "(?i)(?<=\\s)(est|ouest|nord|sud)(?=\\s*$)")),
    # Street type: the leading word ("rue Clark") or the word before the
    # direction ("5e Avenue", "6e Croissant Est").
    type = coalesce(
      stri_extract_first_regex(street_ascii, paste0("^(", type_rx, ")(?=\\s)")),
      stri_extract_first_regex(street_ascii, paste0("(?<=\\s)(", type_rx,
                                                    ")(?=(\\s+(est|ouest|nord|sud))?\\s*$)"))
    ),
    leading_type = grepl(paste0("^(", type_rx, ")\\s"), street_ascii),
    name = ifelse(
      leading_type,
      sub(paste0("^(", type_rx, ")\\s+"), "", street_ascii),
      sub(paste0("\\s+(", type_rx, ")((\\s+(est|ouest|nord|sud))?\\s*)$"), "\\2", street_ascii)
    ),
    addr_key = address_key(name),
    boro = place_key(arrondissement),
    pid = row_number()
  )
stopifnot(!anyDuplicated(permits$no_demande))
# 99999 is a placeholder for an unknown civic number.
permits$civic[permits$civic >= 99999] <- NA_integer_
has_xy <- !is.na(permits$longitude) & !is.na(permits$latitude)

gb$addr_key <- address_key(gb$NOM_VOIE)
gb_df <- st_drop_geometry(gb)
gb_side <- function(deb, fin, arr) {
  tibble(
    gi = seq_len(nrow(gb_df)), addr_key = gb_df$addr_key, gdir = gb_df$DIR_VOIE,
    gtype = stri_trans_general(tolower(gb_df$TYP_VOIE), "Latin-ASCII"),
    boro = place_key(arr), lo = pmin(deb, fin), hi = pmax(deb, fin),
    parity = ifelse(deb %% 2 == fin %% 2, deb %% 2, NA)
  )
}
sides <- bind_rows(
  gb_side(gb_df$DEB_GCH, gb_df$FIN_GCH, gb_df$ARR_GCH),
  gb_side(gb_df$DEB_DRT, gb_df$FIN_DRT, gb_df$ARR_DRT)
) |>
  filter(!is.na(hi), hi > 0, nzchar(addr_key))

permit_pts <- st_as_sf(
  data.frame(pid = permits$pid,
             lon = ifelse(has_xy, permits$longitude, 0),
             lat = ifelse(has_xy, permits$latitude, 0)),
  coords = c("lon", "lat"), crs = 4326
) |>
  st_transform(crs_metric) |>
  st_geometry()

# 1. Address ranges.
cand <- permits |>
  filter(!is.na(civic), nzchar(addr_key)) |>
  select(pid, civic, dir, type, addr_key, boro) |>
  inner_join(sides, by = join_by(addr_key, boro, civic >= lo, civic <= hi),
             relationship = "many-to-many") |>
  filter(is.na(dir) | is.na(gdir) | dir == gdir) |>
  mutate(
    dir_exact = !is.na(dir) & !is.na(gdir) & dir == gdir,
    parity_ok = is.na(parity) | parity == civic %% 2,
    type_ok = !is.na(type) & !is.na(gtype) & type == gtype
  )
# Distances only where they break a tie.
multi <- cand$pid %in% cand$pid[duplicated(cand$pid)] & has_xy[cand$pid]
cand$dist <- NA_real_
cand$dist[multi] <- as.numeric(st_distance(
  permit_pts[cand$pid[multi]], st_geometry(gb)[cand$gi[multi]], by_element = TRUE
))
addr_match <- cand |>
  arrange(pid, desc(dir_exact), desc(parity_ok), desc(type_ok), dist, hi - lo) |>
  distinct(pid, .keep_all = TRUE) |>
  transmute(pid, gi, method = "address")

# 2-3. Spatial fallbacks for permits with coordinates.
left <- permits$pid[has_xy & !permits$pid %in% addr_match$pid]
near_ix <- st_is_within_distance(permit_pts[left], st_geometry(gb),
                                 dist = max(permit_named_radius, permit_any_radius))
near <- tibble(pid = rep(left, lengths(near_ix)), gi = unlist(near_ix))
near$dist <- as.numeric(st_distance(permit_pts[near$pid], st_geometry(gb)[near$gi],
                                    by_element = TRUE))
near <- near |>
  mutate(same_name = gb$addr_key[gi] == permits$addr_key[pid] &
           nzchar(permits$addr_key[pid])) |>
  filter((same_name & dist <= permit_named_radius) | dist <= permit_any_radius) |>
  arrange(pid, desc(same_name), dist) |>
  distinct(pid, .keep_all = TRUE) |>
  transmute(pid, gi, method = ifelse(same_name, "named_near", "nearest"))

# 4. Nearest civic range on the same street, for permits without coordinates.
left <- permits |>
  filter(!has_xy, !pid %in% addr_match$pid, !is.na(civic), nzchar(addr_key)) |>
  select(pid, civic, dir, addr_key, boro)
gap_match <- left |>
  inner_join(sides, by = join_by(addr_key, boro), relationship = "many-to-many") |>
  filter(is.na(dir) | is.na(gdir) | dir == gdir) |>
  mutate(gap = pmax(lo - civic, civic - hi, 0)) |>
  filter(gap <= permit_civic_gap) |>
  arrange(pid, gap) |>
  distinct(pid, .keep_all = TRUE) |>
  transmute(pid, gi, method = "address_gap")

permit_match <- bind_rows(addr_match, near, gap_match)
stopifnot(!anyDuplicated(permit_match$pid))
permit_cw <- permits |>
  select(pid, no_demande, id_permis, date_emission, year, permit_type,
         arrondissement, emplacement) |>
  left_join(permit_match, by = "pid") |>
  mutate(
    ID_TRC = gb$ID_TRC[gi],
    method = coalesce(method, "unmatched"),
    dist_to_permit_m = NA_real_
  )
ok <- !is.na(permit_cw$gi) & has_xy[permit_cw$pid]
permit_cw$dist_to_permit_m[ok] <- round(as.numeric(st_distance(
  permit_pts[permit_cw$pid[ok]], st_geometry(gb)[permit_cw$gi[ok]], by_element = TRUE
)), 1)
permit_cw <- permit_cw |> select(-pid, -gi)
write.csv(permit_cw, file.path(processed_dir, "permit_segment_matches.csv"), row.names = FALSE)

# Borough coverage. Some boroughs enter the permit file late (Outremont only
# from 2016). A borough is covered from the first year its permit count reaches
# half its median yearly count; before that, segment counts are NA, not 0.
boro_years <- permits |>
  count(boro, arrondissement, year) |>
  group_by(boro) |>
  mutate(
    start = min(year[n >= 0.5 * median(n)]),
    first_seen = min(year)
  ) |>
  ungroup()
permit_coverage <- boro_years |>
  distinct(boro, arrondissement, permit_start_year = start, first_seen)
write.csv(permit_coverage |> arrange(arrondissement),
          file.path(processed_dir, "permit_borough_coverage.csv"), row.names = FALSE)

# A segment-year is observed when every side of the segment that lies in the
# City of Montreal is in a covered borough. Segments labelled "N/A" on both
# sides are mostly in other municipalities (Westmount, Mont-Royal, ...), but
# some lie inside the City (e.g. on Île-Bizard). Those take the borough of the
# permits matched to them by address or street name; segments with no such
# permit are never observed.
start_of <- function(arr) {
  permit_coverage$permit_start_year[match(place_key(arr), permit_coverage$boro)]
}
inferred_arr <- permit_cw |>
  filter(!is.na(ID_TRC), method != "nearest") |>
  count(ID_TRC, arrondissement) |>
  arrange(ID_TRC, desc(n)) |>
  distinct(ID_TRC, .keep_all = TRUE)
segment_permit_start <- tibble(
  ID_TRC = gb_df$ID_TRC,
  start_g = start_of(gb_df$ARR_GCH),
  start_d = start_of(gb_df$ARR_DRT),
  start_p = start_of(inferred_arr$arrondissement[match(gb_df$ID_TRC, inferred_arr$ID_TRC)])
) |>
  mutate(permit_start_year = case_when(
    is.na(start_g) & is.na(start_d) ~ as.integer(start_p),
    TRUE ~ as.integer(pmax(start_g, start_d, na.rm = TRUE))
  )) |>
  select(ID_TRC, permit_start_year)

permit_counts <- permit_cw |>
  filter(!is.na(ID_TRC), year %in% panel_years) |>
  mutate(type = permit_types[permit_type]) |>
  count(ID_TRC, year, type) |>
  pivot_wider(names_from = type, values_from = n, names_prefix = "permits_",
              values_fill = 0)
for (v in paste0("permits_", permit_types)) {
  if (!v %in% names(permit_counts)) permit_counts[[v]] <- 0L
}
permit_counts$permits_total <- rowSums(permit_counts[paste0("permits_", permit_types)])

# ---- Yearly panel (no geometry; join on ID_TRC to segments.gpkg) ------------

panel <- segments |>
  st_drop_geometry() |>
  select(ID_TRC, ever_treated, treatment_year, permanent_year,
         treatment_year_missing, seasonal_segment, seasonal_year,
         seasonal_year_missing, full_pedestrianization,
         dist_to_treated_m, nearest_treated_year, dist_to_seasonal_m) |>
  crossing(year = panel_years) |>
  mutate(
    # NA for treated segments whose implementation year is unknown.
    treated = case_when(
      ever_treated == 0 ~ 0L,
      is.na(treatment_year) ~ NA_integer_,
      year >= treatment_year ~ 1L,
      TRUE ~ 0L
    ),
    event_time = year - treatment_year,
    # Seasonal closure in effect that year (NA if the start year is unknown).
    seasonal = case_when(
      seasonal_segment == 0 ~ 0L,
      is.na(seasonal_year) ~ NA_integer_,
      year >= seasonal_year ~ 1L,
      TRUE ~ 0L
    ),
    seasonal_event_time = year - seasonal_year
  ) |>
  left_join(segment_permit_start, by = "ID_TRC") |>
  left_join(permit_counts, by = c("ID_TRC", "year")) |>
  mutate(
    permits_observed = as.integer(!is.na(permit_start_year) & year >= permit_start_year),
    across(c(permits_total, all_of(paste0("permits_", permit_types))),
           ~ ifelse(permits_observed == 1, coalesce(as.integer(.x), 0L), NA_integer_))
  ) |>
  select(-permit_start_year) |>
  relocate(ID_TRC, year, treated, event_time, seasonal, seasonal_event_time)

write.csv(panel, file.path(processed_dir, "montreal_street_segment_panel.csv"),
          row.names = FALSE)

# Remove the geometry-per-year panel written by earlier versions of the script.
old_gpkg <- file.path(processed_dir, "montreal_street_segment_panel.gpkg")
if (file.exists(old_gpkg)) unlink(old_gpkg)
for (f in c("pedestrianization_segment_matches.csv",
            "pedestrianization_manual_review_template.csv")) {
  if (file.exists(file.path(processed_dir, f))) unlink(file.path(processed_dir, f))
}

# ---- Summary -----------------------------------------------------------------

tr <- report |> filter(project_group == "treated")
cat(sprintf("Panel: %s rows = %s segments x %s years (%s-%s).\n",
            format(nrow(panel), big.mark = ","), format(nrow(segments), big.mark = ","),
            length(panel_years), min(panel_years), max(panel_years)))
cat(sprintf("Treated projects (Permanent / Temporaire a permanent): %d matched of %d; %d flagged for review.\n",
            sum(tr$matched_segment_count > 0), nrow(tr), sum(tr$needs_review)))
cat(sprintf("Ever-treated segments: %d (%d with unknown implementation year).\n",
            sum(segments$ever_treated), sum(segments$treatment_year_missing)))
sp <- report |> filter(project_group == "seasonal")
cat(sprintf("Seasonal projects: %d matched of %d. Seasonal segments: %d (%d with unknown year, %d also permanently treated).\n",
            sum(sp$matched_segment_count > 0), nrow(sp), sum(segments$seasonal_segment),
            sum(segments$seasonal_year_missing),
            sum(segments$seasonal_segment == 1 & segments$ever_treated == 1)))
pm <- permit_cw |> filter(year %in% panel_years)
cat(sprintf("Permits %d-%d: %s, matched to a segment: %.1f%% (%s).\n",
            min(panel_years), max(panel_years), format(nrow(pm), big.mark = ","),
            100 * mean(pm$method != "unmatched"),
            paste(sprintf("%s %s", names(table(pm$method)),
                          format(as.integer(table(pm$method)), big.mark = ",")),
                  collapse = ", ")))
cat(sprintf("Address matches: median %.0f m from the permit point, %.1f%% beyond 300 m.\n",
            median(pm$dist_to_permit_m[pm$method == "address"], na.rm = TRUE),
            100 * mean(pm$dist_to_permit_m[pm$method == "address"] > 300, na.rm = TRUE)))
cat(sprintf("Permit coverage: %.1f%% of panel segment-years observed; late boroughs: %s.\n",
            100 * mean(panel$permits_observed),
            paste(with(permit_coverage |> filter(permit_start_year > min(panel_years)),
                       sprintf("%s %d", arrondissement, permit_start_year)), collapse = ", ")))
