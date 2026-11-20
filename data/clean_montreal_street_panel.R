# Clean the Montreal geobase and pedestrianization sources into a yearly
# street-segment panel. This script reads only the files in data/raw.

library(sf)

raw_dir <- file.path("data", "raw")
processed_dir <- file.path("data", "processed")
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)

geobase_path <- file.path(raw_dir, "geobase.json")
ped_path <- file.path(raw_dir, "projetpietonnisation2017.geojson")

stopifnot(file.exists(geobase_path), file.exists(ped_path))

normalize_street_name <- function(x) {
  x <- ifelse(is.na(x), "", as.character(x))
  x <- sub("\\([^)]*\\)", " ", x)
  x <- iconv(x, from = "UTF-8", to = "ASCII//TRANSLIT")
  x <- tolower(x)
  x <- gsub("^(rue|avenue|ave|boul(?:evard)?|boul\\.?|chemin|ch\\.?|place|terrasse|allée|allee|voie|promenade|carrefour|quai|passage)[[:space:].-]*", "", x)
  gsub("[^a-z0-9]", "", x)
}

first_treatment_year <- function(x) {
  year <- suppressWarnings(as.integer(regmatches(x, regexpr("[0-9]{4}", x))))
  if (length(year) == 0) NA_integer_ else year
}

ped <- st_read(ped_path, quiet = TRUE)
geobase <- st_read(geobase_path, quiet = TRUE)

stopifnot(!is.null(ped$MODE_IMPLANTATION), !is.null(ped$ANNEE_IMPLANTATION_1))
stopifnot(!is.null(ped$TOPONYME), !is.null(ped$LIMITES_1), !is.null(ped$LIMITES_2))
stopifnot(!is.null(geobase$ID_TRC), !is.null(geobase$ODONYME))

# Match permanent and temporary-to-permanent projects. The point file is only
# a project catalog, so each project is matched to line segments in the
# geobase by normalized street name and by proximity to both named limits.
permanent_modes <- c("Permanent", "Temporaire à permanent")
ped_treated <- ped[ped$MODE_IMPLANTATION %in% permanent_modes, ]
ped_treated$treatment_year <- vapply(
  ped_treated$ANNEE_IMPLANTATION_1,
  first_treatment_year,
  integer(1)
)
ped_treated <- ped_treated[!is.na(ped_treated$treatment_year), ]

geobase_projected <- st_transform(geobase, 32188)
ped_projected <- st_transform(ped_treated, 32188)

projected_name_norm <- normalize_street_name(geobase_projected$ODONYME)
matched_segment_ids <- character(0)
match_rows <- list()

for (i in seq_len(nrow(ped_projected))) {
  project <- ped_projected[i, ]

  name_parts <- strsplit(
    gsub("\\([^)]*\\)", " ", project$TOPONYME),
    "[,\n]+",
    perl = TRUE
  )[[1]]
  name_parts <- trimws(name_parts)
  name_parts <- name_parts[nzchar(name_parts)]

  candidate_mask <- rep(FALSE, nrow(geobase_projected))
  if (length(name_parts) > 0) {
    normalized_parts <- normalize_street_name(name_parts)
    candidate_mask <- projected_name_norm %in% normalized_parts
  }

  candidates <- geobase_projected[candidate_mask, ]
  matched_ids <- character(0)

  if (nrow(candidates) > 0) {
    limit1_norm <- normalize_street_name(project$LIMITES_1)
    limit2_norm <- normalize_street_name(project$LIMITES_2)

    limit1_mask <- projected_name_norm == limit1_norm
    limit2_mask <- projected_name_norm == limit2_norm
    if (!any(limit1_mask) && nzchar(limit1_norm)) {
      limit1_mask <- grepl(limit1_norm, projected_name_norm, fixed = TRUE)
    }
    if (!any(limit2_mask) && nzchar(limit2_norm)) {
      limit2_mask <- grepl(limit2_norm, projected_name_norm, fixed = TRUE)
    }

    limit1_lines <- geobase_projected[limit1_mask, ]
    limit2_lines <- geobase_projected[limit2_mask, ]

    if (nrow(limit1_lines) > 0 && nrow(limit2_lines) > 0) {
      for (j in seq_len(nrow(candidates))) {
        dist1 <- as.numeric(st_distance(candidates[j, ], limit1_lines))
        dist2 <- as.numeric(st_distance(candidates[j, ], limit2_lines))

        # A 25-metre tolerance accounts for network snapping and naming
        # differences between the pedestrian catalog and geobase.
        if (min(dist1) <= 25 && min(dist2) <= 25) {
          matched_ids <- c(matched_ids, as.character(candidates$ID_TRC[j]))
        }
      }
    }
  }

  matched_ids <- sort(unique(matched_ids))
  matched_segment_ids <- sort(unique(c(matched_segment_ids, matched_ids)))
  candidate_ids <- if (nrow(candidates) > 0) {
    sort(unique(as.character(candidates$ID_TRC)))
  } else {
    character(0)
  }
  candidate_names <- if (nrow(candidates) > 0) {
    sort(unique(as.character(candidates$ODONYME)))
  } else {
    character(0)
  }
  match_rows[[i]] <- data.frame(
    ID_PROJET = as.character(project$ID_PROJET),
    NOM_PROJET = as.character(project$NOM_PROJET),
    TOPONYME = as.character(project$TOPONYME),
    LIMITES_1 = as.character(project$LIMITES_1),
    LIMITES_2 = as.character(project$LIMITES_2),
    treatment_year = project$treatment_year,
    candidate_segment_count = nrow(candidates),
    matched_segment_count = length(matched_ids),
    matched_segment_ids = paste(matched_ids, collapse = ";"),
    candidate_segment_ids = paste(candidate_ids, collapse = ";"),
    candidate_odonymes = paste(candidate_names, collapse = ";"),
    pedestrian_longitude = st_coordinates(project)[1, "X"],
    pedestrian_latitude = st_coordinates(project)[1, "Y"],
    stringsAsFactors = FALSE
  )
}

match_report <- do.call(rbind, match_rows)
write.csv(
  match_report,
  file.path(processed_dir, "pedestrianization_segment_matches.csv"),
  row.names = FALSE
)

manual_template <- subset(match_report, matched_segment_count == 0)
manual_template$matched_segment_ids <- ""
write.csv(
  manual_template,
  file.path(processed_dir, "pedestrianization_manual_review_template.csv"),
  row.names = FALSE
)

manual_mapping_path <- file.path("data", "pedestrianization_manual_mappings.csv")
if (file.exists(manual_mapping_path)) {
  manual_mapping <- read.csv(manual_mapping_path, stringsAsFactors = FALSE)
  required_mapping_fields <- c("ID_PROJET", "matched_segment_ids")
  if (!all(required_mapping_fields %in% names(manual_mapping))) {
    stop("data/pedestrianization_manual_mappings.csv must contain ID_PROJET and matched_segment_ids")
  }
  for (i in seq_len(nrow(manual_mapping))) {
    project_row <- which(match_report$ID_PROJET == manual_mapping$ID_PROJET[i])
    if (length(project_row) == 1 && nzchar(manual_mapping$matched_segment_ids[i])) {
      match_report$matched_segment_ids[project_row] <- manual_mapping$matched_segment_ids[i]
      mapped_count <- length(strsplit(manual_mapping$matched_segment_ids[i], ";", fixed = TRUE)[[1]])
      match_report$matched_segment_count[project_row] <- mapped_count
    }
  }
}

# Assign treatment year to every matched geobase segment. If a project
# matches a segment with a different year, the earliest year is used.
treatment_lookup <- match_report
treatment_lookup <- do.call(rbind, lapply(seq_len(nrow(treatment_lookup)), function(i) {
  ids <- treatment_lookup$matched_segment_ids[i]
  if (!nzchar(ids)) return(NULL)
  data.frame(
    ID_TRC = strsplit(ids, ";", fixed = TRUE)[[1]],
    treatment_year = treatment_lookup$treatment_year[i],
    stringsAsFactors = FALSE
  )
}))

if (nrow(treatment_lookup) > 0) {
  earliest_treatment <- aggregate(
    treatment_year ~ ID_TRC,
    data = treatment_lookup,
    FUN = min
  )
  segment_treatment_year <- setNames(
    earliest_treatment$treatment_year,
    earliest_treatment$ID_TRC
  )
} else {
  segment_treatment_year <- setNames(integer(0), character(0))
}

segment_ids <- as.character(geobase_projected$ID_TRC)
treatment_year <- unname(segment_treatment_year[segment_ids])
treatment_year[is.na(treatment_year)] <- NA_integer_
geobase_projected$treatment_year <- treatment_year
geobase_projected$segment_length_m <- as.numeric(st_length(geobase_projected))
segment_centroids <- st_centroid(geobase_projected)
centroid_wgs84 <- st_transform(segment_centroids, 4326)
geobase_projected$centroid_lon <- st_coordinates(centroid_wgs84)[, "X"]
geobase_projected$centroid_lat <- st_coordinates(centroid_wgs84)[, "Y"]

years <- 2000:2017
panel_parts <- vector("list", length(years))

for (k in seq_along(years)) {
  year <- years[k]
  segment <- geobase_projected
  segment$year <- year
  segment$treated_segment <- ifelse(!is.na(segment$treatment_year), 1L, 0L)
  segment$treatment <- as.integer(
    !is.na(segment$treatment_year) & year >= segment$treatment_year
  )
  panel_parts[[k]] <- segment
}

panel <- do.call(rbind, panel_parts)
panel <- st_as_sf(panel)

panel$segment_id <- as.character(panel$ID_TRC)
panel$odonyme <- panel$ODONYME

panel_output <- panel[c(
  "segment_id", "year", "treated_segment", "treatment", "treatment_year",
  "odonyme", "segment_length_m", "centroid_lon", "centroid_lat"
)]

gpkg_path <- file.path(processed_dir, "montreal_street_segment_panel.gpkg")
csv_path <- file.path(processed_dir, "montreal_street_segment_panel.csv")

if (file.exists(gpkg_path)) unlink(gpkg_path)
st_write(panel_output, gpkg_path, delete_dsn = TRUE, quiet = TRUE)

panel_df <- st_drop_geometry(panel_output)
write.csv(panel_df, csv_path, row.names = FALSE)

cat(sprintf(
  "Wrote %s panel rows for %s geobase segments.\n",
  nrow(panel_df),
  length(unique(panel_df$segment_id))
))
cat(sprintf(
  "Matched %s of %s permanent/converted pedestrian projects to %s geobase segments.\n",
  sum(match_report$matched_segment_count > 0),
  nrow(match_report),
  length(unique(treatment_lookup$ID_TRC))
))
