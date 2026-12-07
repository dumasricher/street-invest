# Street-name and borough keys shared by data/clean_montreal_street_panel.R
# and data/clean_address_panel.R, so permits, geobase segments and address
# points are normalized identically. Needs stringi.
# Also the use-band classification of buildings from 2000-2003 permits
# (bottom of the file), used by data/build_location_rasters.R.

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

# ---- Use bands: buildings by use from pre-treatment permits ------------------
# One use per building, for the use bands of the location raster and the 50 m
# use counts per address written with it. Needs data.table, stringi and sf.
# Not building use (the address-level building_use of
# data/clean_address_panel.R), which has its own labels and window; see
# GLOSSARY.md.

# The five uses in precedence order: a permit or building that could take
# several uses takes the first. The one list of use names: the raster's use
# bands are use_<use> and the address counts use_<use>_50m.
use_levels <- c("mixed", "commercial", "industrial", "institutional", "residential")

# Use of a permit from its building type (description_type_batiment) and
# building category (description_categorie_batiment), case- and
# accent-insensitive. The category labels only "Mixte" (mixed) and "Édifice à
# bureau" (commercial). Each use is a pattern on the type or category; a
# permit matching several takes the first in use_levels. One exception: the
# type "Services publics" is institutional, not a service, so it is kept out
# of the commercial pattern. NA when nothing matches (type "Non", "Usage
# Multiple", blank or unlisted).
permit_use <- function(type, category) {
  norm <- function(x) trimws(stri_trans_general(tolower(fcoalesce(as.character(x), "")), "Latin-ASCII"))
  t <- norm(type)
  k <- norm(category)
  is_use <- cbind(
    mixed = grepl("mixte|commercial - habitation", t) | k == "mixte",
    commercial = (grepl("commerc|detail|service", t) & !grepl("services? publics?", t)) |
      k == "edifice a bureau",
    industrial = grepl("industri", t),
    institutional = grepl("gouvern|public|institution|communautaire|equi\\.? ?colle", t),
    residential = grepl("residentiel|habitation", t))
  stopifnot(identical(colnames(is_use), use_levels))
  first <- max.col(is_use, ties.method = "first")
  fifelse(rowSums(is_use) > 0, use_levels[first], NA_character_)
}

# Buildings with a labelled permit issued in `years`, and the permits behind
# them. A building is the matched address (ID_ADRESSE) of an address-matched
# permit, placed at the address point. A permit without an address match is
# placed at its own coordinates or, without them, at its matched segment's
# midpoint, and such permits at the same point are one building: the permits
# with neither an address match nor coordinates on one segment collapse to a
# single building at its midpoint. `segments` is the segment layer and
# `mid_xy` its midpoint matrix (columns X, Y) in the same row order.
# Returns a list:
#   buildings: building (key), by_address, x, y (EPSG:32188, NA when the
#     permit has no location), use (first in use_levels over its permits),
#     n_permits, first_year, last_year (issue years of its labelled permits);
#   permits: no_demande, date_emission (as read) and building of each permit
#     that contributes.
pre_treatment_buildings <- function(permits_path, addr_match_path, points_path, seg_match_path,
                                    segments, mid_xy, years = 2000:2003) {
  p <- fread(permits_path, select = c("no_demande", "date_emission", "description_type_batiment",
                                      "description_categorie_batiment", "loc_x", "loc_y"),
             colClasses = c(no_demande = "character", date_emission = "character"))
  p[, year := as.integer(substr(date_emission, 1, 4))]
  p <- p[year %in% years]
  p[, use := permit_use(description_type_batiment, description_categorie_batiment)]
  p <- p[!is.na(use)]
  am <- fread(addr_match_path, select = c("no_demande", "ID_ADRESSE"),
              colClasses = c(no_demande = "character", ID_ADRESSE = "character"))
  sm <- fread(seg_match_path, select = c("no_demande", "ID_TRC"),
              colClasses = c(no_demande = "character", ID_TRC = "character"))
  p[, ID_ADRESSE := am$ID_ADRESSE[match(no_demande, am$no_demande)]]
  p[ID_ADRESSE %in% "", ID_ADRESSE := NA]
  p[, by_address := !is.na(ID_ADRESSE)]
  no_xy <- is.na(p$loc_x) | is.na(p$loc_y)
  j <- match(sm$ID_TRC[match(p$no_demande[no_xy], sm$no_demande)], segments$ID_TRC)
  p[no_xy, `:=`(loc_x = mid_xy[j, "X"], loc_y = mid_xy[j, "Y"])]
  pts <- st_read(points_path, layer = "address_points", quiet = TRUE)
  stopifnot(st_crs(pts)$epsg == 32188)
  pxy <- st_coordinates(pts)
  i <- match(p$ID_ADRESSE, pts$ID_ADRESSE)
  stopifnot(!anyNA(i[p$by_address]))
  p[, `:=`(x = fifelse(by_address, pxy[i, "X"], loc_x), y = fifelse(by_address, pxy[i, "Y"], loc_y))]
  p[, building := fcase(by_address, paste0("addr_", ID_ADRESSE),
                        is.na(x), paste0("permit_", no_demande),
                        default = sprintf("xy_%.1f_%.1f", x, y))]
  b <- p[, .(by_address = by_address[1], x = x[1], y = y[1],
             use = use_levels[min(match(use, use_levels))], n_permits = .N,
             first_year = min(year), last_year = max(year)), by = building]
  list(buildings = b[order(building)], permits = p[, .(no_demande, date_emission, building)])
}
