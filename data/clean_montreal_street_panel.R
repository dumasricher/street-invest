# Build a yearly street-segment panel of pedestrianization treatment for
# Montreal from the City's open-data geobase (street centreline segments) and
# the 2017 pedestrian-street project catalog.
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

segments_path <- file.path(processed_dir, "montreal_street_segments.gpkg")
st_write(segments, segments_path, layer = "segments", delete_dsn = TRUE, quiet = TRUE)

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
