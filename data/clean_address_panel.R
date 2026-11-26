# Build the address-level permit data: building permits matched to the City's
# address points, for an address (property) x year panel around pedestrianized
# streets.
#
# Units are address points (data/raw/address_points.csv, from
# data/fetch_address_points.R): one civic number or civic range ("#6215-23")
# of the 2020 snapshot, in the City of Montreal. A permit is matched to the
# point of the same street whose civic range contains the permit's number:
#   address    same street key and direction, civic number inside the point's
#              range with matching parity. Several candidates (the same street
#              name in two boroughs, overlapping ranges) are resolved by
#              distance to the permit point (or, without coordinates, to the
#              permit's matched segment); the chosen point must lie within
#              max_match_dist metres of it.
#   unmatched  everything else: the number is not among the 2020 points (for
#              example a building demolished before 2020), the street name
#              differs, or the nearest candidate is too far.
# There is no spatial fallback: a permit is never given to a neighbouring
# address.
#
# Each point also gets its nearest geobase segment (borough, permit coverage)
# and its distance to the nearest permanent and seasonal pedestrianized
# segment. Points are a 2020 snapshot: an address created after 2000 (new
# building, renumbering) is in the universe, and an address that disappeared
# before 2020 is not. first_construction_year flags the first.
#
# building_use classifies each address from the building type
# (description_type_batiment) of its permits issued before use_cutoff, so it
# is fixed before any address is treated: residential, business (commercial,
# service, industrial), mixed (mixed-use buildings, or both residential and
# business permits), other (public, institutional, ...), or NA without a
# permit before use_cutoff.
#
# Run from the repository root, after data/clean_montreal_street_panel.R:
#   Rscript data/clean_address_panel.R
#
# Inputs:  data/raw/address_points.csv, data/raw/permis-construction.csv,
#          data/processed/permit_segment_matches.csv,
#          data/processed/montreal_street_segments.gpkg,
#          data/processed/montreal_street_segment_panel.csv
# Outputs: data/processed/address_points.gpkg (one row per point),
#          data/processed/address_permit_counts.csv (address-years with at
#            least one permit, 2000-2017; all other observed years are 0),
#          data/processed/permit_address_matches.csv (permit crosswalk)

suppressPackageStartupMessages({
  library(sf)
  library(data.table)
  library(stringi)
})
source(file.path("data", "address_helpers.R"))  # street_key, address_key, place_key

# ---- Settings ----------------------------------------------------------------

raw_dir       <- file.path("data", "raw")
processed_dir <- file.path("data", "processed")
panel_years   <- 2000:2017
crs_metric    <- 32188
max_match_dist <- 300  # metres; permit coordinates are lot centroids
permit_types  <- c(CO = "construction", TR = "transformation",
                   DE = "demolition", CA = "certificate")
dirs <- c(E = "Est", O = "Ouest", N = "Nord", S = "Sud")

# ---- Address points ----------------------------------------------------------

pts <- fread(file.path(raw_dir, "address_points.csv"), encoding = "UTF-8")
pts[, `:=`(
  addr_key = address_key(trimws(paste(LIEN, SPECIFIQUE))),
  dir = unname(dirs[ORIENTATION]),
  parity = fifelse(ADDR_DE %% 2 == ADDR_A %% 2, ADDR_DE %% 2, NA_real_)
)]
pts[, `:=`(
  address = trimws(gsub("\\s+", " ", paste0(
    ADDR_DE, fifelse(ADDR_A > ADDR_DE, paste0("-", ADDR_A), ""), " ",
    GENERIQUE, " ", LIEN, " ", SPECIFIQUE, " ", fifelse(is.na(dir), "", dir))))
)]
pts_sf <- st_as_sf(pts[, .(ID_ADRESSE, address, X, Y)], coords = c("X", "Y"),
                   crs = crs_metric, remove = FALSE)

# ---- Permits -----------------------------------------------------------------

permits_path <- file.path(raw_dir, "permis-construction.csv")
if (startsWith(readLines(permits_path, n = 1, warn = FALSE), "version https://git-lfs")) {
  stop(permits_path, " is a Git LFS pointer: run `git lfs pull`.")
}
permits <- fread(permits_path, encoding = "UTF-8",
                 select = c("no_demande", "date_emission", "code_type_base_demande",
                            "emplacement", "longitude", "latitude", "description_type_batiment"),
                 colClasses = c(no_demande = "character"))
seg_match <- fread(file.path(processed_dir, "permit_segment_matches.csv"),
                   select = c("no_demande", "ID_TRC"),
                   colClasses = c(no_demande = "character", ID_TRC = "character"))
permits <- seg_match[permits, on = "no_demande"]
stopifnot(!anyDuplicated(permits$no_demande))

# Same parsing as the segment matching in clean_montreal_street_panel.R, with
# the street types of the address points.
type_rx <- paste(unique(stri_trans_general(tolower(pts$GENERIQUE[nzchar(pts$GENERIQUE)]),
                                           "Latin-ASCII")), collapse = "|")
permits[, `:=`(
  year = as.integer(substr(date_emission, 1, 4)),
  permit_type = permit_types[code_type_base_demande],
  civic = suppressWarnings(as.integer(sub("^\\s*(\\d+).*$", "\\1", emplacement))),
  street = trimws(sub("^\\s*\\d+\\s*([A-Za-z](\\s|$))?\\s*", "", emplacement))
)]
permits[civic >= 99999, civic := NA_integer_]  # placeholder for an unknown number
permits[, street_ascii := stri_trans_general(tolower(street), "Latin-ASCII")]
permits[, `:=`(
  dir = stri_trans_totitle(stri_extract_last_regex(street, "(?i)(?<=\\s)(est|ouest|nord|sud)(?=\\s*$)")),
  name = fifelse(
    grepl(paste0("^(", type_rx, ")\\s"), street_ascii),
    sub(paste0("^(", type_rx, ")\\s+"), "", street_ascii),
    sub(paste0("\\s+(", type_rx, ")((\\s+(est|ouest|nord|sud))?\\s*)$"), "\\2", street_ascii)
  )
)]
permits[, `:=`(addr_key = address_key(name), pid = .I)]

# Permit location: its point, else the midpoint of its matched segment.
segments <- st_read(file.path(processed_dir, "montreal_street_segments.gpkg"),
                    layer = "segments", quiet = TRUE)
has_xy <- !is.na(permits$longitude) & !is.na(permits$latitude)
loc <- st_as_sf(data.frame(lon = fifelse(has_xy, permits$longitude, 0),
                           lat = fifelse(has_xy, permits$latitude, 0)),
                coords = c("lon", "lat"), crs = 4326) |> st_transform(crs_metric) |> st_coordinates()
seg_mid <- st_coordinates(st_point_on_surface(st_geometry(segments)))
mi <- match(permits$ID_TRC, segments$ID_TRC)
permits[, `:=`(
  lx = fifelse(has_xy, loc[, 1], seg_mid[mi, 1]),
  ly = fifelse(has_xy, loc[, 2], seg_mid[mi, 2]),
  loc_source = fcase(has_xy, "permit point", !is.na(mi), "segment", default = "none")
)]

# ---- Match permits to address points -----------------------------------------

cand <- permits[!is.na(civic) & nzchar(addr_key), .(pid, civic, dir, addr_key, lx, ly)][
  pts[, .(ID_ADRESSE, addr_key, pdir = dir, lo = ADDR_DE, hi = ADDR_A, parity, X, Y)],
  on = .(addr_key, civic >= lo, civic <= hi), nomatch = NULL, allow.cartesian = TRUE,
  .(pid, ID_ADRESSE, civic = x.civic, dir, pdir, parity, lx, ly, X, Y)]
cand <- cand[(is.na(dir) | is.na(pdir) | dir == pdir) & (is.na(parity) | parity == civic %% 2)]
cand[, dist := sqrt((X - lx)^2 + (Y - ly)^2)]
cand[, n_cand := .N, by = pid]
# Nearest candidate; without any permit location, only a unique candidate.
setorder(cand, pid, dist)
best <- cand[, .SD[1], by = pid][(!is.na(dist) & dist <= max_match_dist) | (is.na(dist) & n_cand == 1)]

matches <- best[permits[, .(pid, no_demande, year, permit_type, emplacement, loc_source,
                            building_type = description_type_batiment)], on = "pid"]
matches[, method := fifelse(is.na(ID_ADRESSE), "unmatched", "address")]
matches[, dist_to_permit_m := round(dist, 1)]
fwrite(matches[order(pid), .(no_demande, year, permit_type, emplacement, ID_ADRESSE,
                             method, loc_source, candidates = n_cand, dist_to_permit_m)],
       file.path(processed_dir, "permit_address_matches.csv"))

# ---- Address attributes ------------------------------------------------------

# Street segment of each address: the nearest segment of the same street (same
# key as the permit matching), so a corner address is not given the cross
# street. If its street has no segment within max_segment_dist, the nearest
# segment of any street. The segment gives the borough and the first year
# permits are observed.
max_segment_dist <- 100  # metres
seg_key <- address_key(segments$NOM_VOIE)
nearest <- st_nearest_feature(pts_sf, segments)
same_street <- rep(NA_integer_, nrow(pts))
for (k in intersect(unique(pts$addr_key), seg_key)) {
  pi <- which(pts$addr_key == k)
  si <- which(seg_key == k)
  same_street[pi] <- si[st_nearest_feature(pts_sf[pi, ], segments[si, ])]
}
d_same <- rep(Inf, nrow(pts))
ok <- !is.na(same_street)
d_same[ok] <- as.numeric(st_distance(pts_sf[ok, ], segments[same_street[ok], ], by_element = TRUE))
use_same <- d_same <= max_segment_dist
pts_sf$segment_method <- fifelse(use_same, "same street", "nearest, other street")
nearest[use_same] <- same_street[use_same]
seg_panel <- fread(file.path(processed_dir, "montreal_street_segment_panel.csv"),
                   select = c("ID_TRC", "year", "permits_observed"),
                   colClasses = c(ID_TRC = "character"))
seg_start <- seg_panel[permits_observed == 1, .(permit_start_year = min(year)), by = ID_TRC]
# Observation must run to the end of the panel once it starts.
stopifnot(seg_panel[seg_start, on = "ID_TRC"][year >= permit_start_year, all(permits_observed == 1)])

ped_dist <- function(flag) {
  ped <- segments[flag, ]
  as.numeric(st_distance(pts_sf, ped[st_nearest_feature(pts_sf, ped), ], by_element = TRUE))
}
pts_sf$ID_TRC <- segments$ID_TRC[nearest]
pts_sf$dist_to_segment_m <- round(as.numeric(st_distance(pts_sf, segments[nearest, ], by_element = TRUE)), 1)
pts_sf$borough <- fifelse(segments$ARR_GCH[nearest] != "N/A", segments$ARR_GCH[nearest],
                          segments$ARR_DRT[nearest])
pts_sf$permit_start_year <- seg_start$permit_start_year[match(pts_sf$ID_TRC, seg_start$ID_TRC)]
pts_sf$dist_to_treated_m <- round(ped_dist(segments$ever_treated == 1), 1)
pts_sf$dist_to_seasonal_m <- round(ped_dist(segments$seasonal_segment == 1), 1)

in_panel <- matches[method == "address" & year %in% panel_years]
hist <- in_panel[, .(permits_2000_2017 = .N, first_permit_year = min(year),
                     first_construction_year = if (any(permit_type == "construction"))
                       min(year[permit_type == "construction"]) else NA_integer_),
                 by = ID_ADRESSE]
i <- match(pts_sf$ID_ADRESSE, hist$ID_ADRESSE)
pts_sf$permits_2000_2017 <- fcoalesce(hist$permits_2000_2017[i], 0L)
pts_sf$first_permit_year <- hist$first_permit_year[i]
pts_sf$first_construction_year <- hist$first_construction_year[i]

use_cutoff <- 2004  # first treatment cohort
bt <- matches[method == "address" & year < use_cutoff,
              .(ID_ADRESSE, type = stri_trans_general(tolower(building_type), "Latin-ASCII"))]
bt[, use := fcase(grepl("mixte|commercial - habitation", type), "mixed",
                  grepl("^residentiel$|habitation", type), "residential",
                  grepl("commerc|service|industri", type), "business",
                  default = "other")]
use <- bt[, .(building_use = fcase(any(use == "mixed") | (any(use == "residential") & any(use == "business")), "mixed",
                                   any(use == "residential"), "residential",
                                   any(use == "business"), "business",
                                   default = "other")), by = ID_ADRESSE]
pts_sf$building_use <- use$building_use[match(pts_sf$ID_ADRESSE, use$ID_ADRESSE)]
pts_sf$X <- NULL; pts_sf$Y <- NULL
st_write(pts_sf, file.path(processed_dir, "address_points.gpkg"), layer = "address_points",
         delete_dsn = TRUE, quiet = TRUE)

# ---- Address-year permit counts ----------------------------------------------

# Only years in which the address's segment is observed; zeros are implicit.
in_panel <- in_panel[pts_sf$permit_start_year[match(ID_ADRESSE, pts_sf$ID_ADRESSE)] <= year]
counts <- dcast(in_panel, ID_ADRESSE + year ~ permit_type, fun.aggregate = length,
                value.var = "pid")
for (v in permit_types) if (!v %in% names(counts)) counts[, (v) := 0L]
setnames(counts, unname(permit_types), paste0("permits_", permit_types))
counts[, permits_total := rowSums(.SD), .SDcols = paste0("permits_", permit_types)]
counts[, ID_TRC := pts_sf$ID_TRC[match(ID_ADRESSE, pts_sf$ID_ADRESSE)]]
setcolorder(counts, c("ID_ADRESSE", "ID_TRC", "year"))
fwrite(counts[order(ID_ADRESSE, year)],file.path(processed_dir, "address_permit_counts.csv"))

# ---- Summary -----------------------------------------------------------------

pm <- matches[year %in% panel_years]
cat(sprintf("Address points: %s; permits %d-%d: %s, matched to an address: %.1f%%.\n",
            format(nrow(pts_sf), big.mark = ","), min(panel_years), max(panel_years),
            format(nrow(pm), big.mark = ","), 100 * mean(pm$method == "address")))
cat("Street segment assignment:\n")
print(table(pts_sf$segment_method))
cat(sprintf("Addresses per segment: median %.0f; segments with an address: %s.\n",
            median(table(pts_sf$ID_TRC)), format(uniqueN(pts_sf$ID_TRC), big.mark = ",")))
cat("Match rate by permit type:\n")
print(pm[, .(permits = .N, matched = round(100 * mean(method == "address"), 1)), by = permit_type])
cat(sprintf("Matched permits: median %.0f m from the permit point; %.1f%% had several candidates.\n",
            median(pm[method == "address" & loc_source == "permit point", dist_to_permit_m]),
            100 * mean(pm[method == "address", n_cand > 1])))
cat("Unmatched permits by reason:\n")
print(pm[method == "unmatched", .N, by = .(reason = fcase(
  !pid %in% permits[!is.na(civic) & nzchar(addr_key), pid], "no civic number or street",
  pid %in% cand$pid, "nearest candidate too far or ambiguous",
  default = "number or street not among address points"))])
cat(sprintf("Address-years with a permit: %s; addresses with any permit 2000-2017: %s (%.1f%%).\n",
            format(nrow(counts), big.mark = ","),
            format(sum(pts_sf$permits_2000_2017 > 0), big.mark = ","),
            100 * mean(pts_sf$permits_2000_2017 > 0)))
cat(sprintf("Addresses within 50 m of a permanent pedestrianized segment: %d; within 200 m: %d.\n",
            sum(pts_sf$dist_to_treated_m <= 50), sum(pts_sf$dist_to_treated_m <= 200)))
cat(sprintf("Addresses whose first 2000-2017 permit is new construction: %s.\n",
            format(sum(pts_sf$first_construction_year == pts_sf$first_permit_year, na.rm = TRUE),
                   big.mark = ",")))
cat(sprintf("Building use from permits before %d:\n", use_cutoff))
print(table(pts_sf$building_use, useNA = "ifany"))
