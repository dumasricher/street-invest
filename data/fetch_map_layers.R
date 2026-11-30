# Fetch vector context layers for the paper's maps: administrative boundaries
# (boroughs and linked cities) and metro lines. Writes them to data/raw/
# (Git LFS), so the figure scripts never need the network.
#
# Run from the repository root, only to refresh the files (then update
# data/raw/SHA256SUMS.txt):
#   Rscript data/fetch_map_layers.R
#
# Outputs:
#   data/raw/admin_boundaries.geojson: City of Montreal administrative limits
#     of the agglomeration (boroughs and linked cities), WGS 84, from
#     https://donnees.montreal.ca/dataset/limites-administratives-agglomeration
#   data/raw/metro_lines_osm.geojson: metro tracks (OpenStreetMap
#     railway=subway ways without a service tag, Overpass API), WGS 84

suppressPackageStartupMessages({
  library(sf)
  library(jsonlite)
  library(curl)
})

# ---- Settings ----------------------------------------------------------------

boundaries_url <- paste0(
  "https://donnees.montreal.ca/dataset/9797a946-9da8-41ec-8815-f6b276dec7e9/",
  "resource/e18bfd07-edc8-4ce8-8a5a-3b617662a794/download/",
  "limites-administratives-agglomeration.geojson"
)
boundaries_path <- file.path("data", "raw", "admin_boundaries.geojson")
metro_path      <- file.path("data", "raw", "metro_lines_osm.geojson")
bbox            <- "45.40,-73.98,45.71,-73.47"  # south, west, north, east

# ---- Administrative boundaries -----------------------------------------------

# Download to a temporary file and replace the committed copy only once the
# new one reads as the expected layer.
tmp <- tempfile(fileext = ".geojson")
curl_download(boundaries_url, tmp, quiet = TRUE)
b <- st_read(tmp, quiet = TRUE)
stopifnot(nrow(b) > 0, all(b$TYPE %in% c("Arrondissement", "Ville liée")))
stopifnot(file.copy(tmp, boundaries_path, overwrite = TRUE))
message("Boundaries: ", nrow(b), " polygons")

# ---- Metro lines -------------------------------------------------------------

overpass <- function(query, tries = 3) {
  servers <- c("https://overpass-api.de/api/interpreter",
               "https://overpass.kumi.systems/api/interpreter")
  attempts <- expand.grid(url = servers, try = seq_len(tries), stringsAsFactors = FALSE)
  for (k in seq_len(nrow(attempts))) {
    url <- attempts$url[k]
    h <- curl::handle_setopt(curl::new_handle(),
                             postfields = paste0("data=", URLencode(query, reserved = TRUE)),
                             timeout = 300)
    # Network errors (timeouts, resets) count as a failed attempt, like a bad status.
    res <- tryCatch(curl::curl_fetch_memory(url, handle = h), error = function(e) e)
    if (!inherits(res, "error") && res$status_code == 200) {
      out <- fromJSON(rawToChar(res$content), simplifyVector = FALSE)
      # Overpass reports a timed-out query as HTTP 200 with a remark.
      if (is.null(out$remark) && length(out$elements) > 0) return(out)
      problem <- paste("an incomplete reply:", if (is.null(out$remark)) "no elements" else out$remark)
    } else {
      problem <- if (inherits(res, "error")) conditionMessage(res) else paste("HTTP", res$status_code)
    }
    if (k == nrow(attempts)) break
    message(url, " gave ", problem, "; retrying")
    Sys.sleep(10)
  }
  stop("Overpass query failed: ", problem)
}

# Main-line metro tracks (yards and sidings, tagged service=*, are left out).
# The maps draw them as one faint context layer, so lines are not told apart.
query <- sprintf('[out:json][timeout:120];
way["railway"="subway"][!"service"](%s);
out tags geom;', bbox)
ways <- overpass(query)$elements
metro <- st_sf(
  way_id = vapply(ways, function(w) as.character(w$id), ""),
  tunnel = vapply(ways, function(w) if (is.null(w$tags$tunnel)) "no" else w$tags$tunnel, ""),
  geometry = st_sfc(lapply(ways, function(w) {
    st_linestring(do.call(rbind, lapply(w$geometry, function(p) c(p$lon, p$lat))))
  }), crs = 4326)
)
message("Metro: ", nrow(metro), " track ways, ",
        round(sum(as.numeric(st_length(metro))) / 1000), " km")
stopifnot(nrow(metro) > 0)
st_write(metro, metro_path, delete_dsn = TRUE, quiet = TRUE)
