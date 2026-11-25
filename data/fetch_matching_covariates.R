# Download the raw inputs for the matching covariates and save fixed copies in
# data/raw/ (Git LFS), so data/clean_montreal_street_panel.R never needs the
# network or an API key:
#   - data/raw/metro_stations_osm.geojson: STM metro stations from
#     OpenStreetMap (Overpass API). The STM's own shapefile
#     (donnees.montreal.ca/dataset/stm-traces-des-lignes-de-bus-et-de-metro)
#     was unavailable when this was written (stm.info down for maintenance).
#   - data/raw/census2006_da_montreal.gpkg: 2006 Census dissemination areas
#     (DA) for the island of Montreal (census division 2466), via cancensus.
#
# Needs a CensusMapper API key in CM_API_KEY (cancensus::set_cancensus_api_key).
# Run from the repository root, then update data/raw/SHA256SUMS.txt:
#   Rscript data/fetch_matching_covariates.R

suppressPackageStartupMessages({
  library(sf)
  library(jsonlite)
  library(cancensus)
})

raw_dir <- file.path("data", "raw")
metro_path  <- file.path(raw_dir, "metro_stations_osm.geojson")
census_path <- file.path(raw_dir, "census2006_da_montreal.gpkg")

# ---- Metro stations (OpenStreetMap) ------------------------------------------

# Subway station nodes in a box around the island. REM (light rail, 2023+)
# stations are tagged with another operator and dropped in the cleaner.
bbox <- "45.38,-73.99,45.72,-73.45"
query <- sprintf(paste0(
  '[out:json][timeout:60];(node["railway"="station"]["station"="subway"](%s);',
  'node["public_transport"="station"]["subway"="yes"](%s););out body;'), bbox, bbox)
overpass <- function(query, tries = 3) {
  servers <- c("https://overpass-api.de/api/interpreter",
               "https://overpass.kumi.systems/api/interpreter")
  for (i in seq_len(tries)) for (url in servers) {
    h <- curl::handle_setopt(curl::new_handle(),
                             postfields = paste0("data=", URLencode(query, reserved = TRUE)))
    res <- curl::curl_fetch_memory(url, handle = h)
    if (res$status_code == 200) return(fromJSON(rawToChar(res$content)))
    message(url, " returned HTTP ", res$status_code, "; retrying")
    Sys.sleep(5 * i)
  }
  stop("Overpass API unavailable")
}
osm <- overpass(query)$elements
tags <- osm$tags
metro <- st_as_sf(data.frame(
  osm_id = osm$id,
  name = tags$name,
  operator = tags$operator,
  network = tags$network,
  start_date = tags$start_date,
  lon = osm$lon, lat = osm$lat
), coords = c("lon", "lat"), crs = 4326, remove = FALSE)
metro <- metro[!duplicated(metro$osm_id), ]
st_write(metro, metro_path, delete_dsn = TRUE, quiet = TRUE)
message("Saved ", metro_path, " (", nrow(metro), " stations, downloaded ", Sys.Date(), ")")

# ---- 2006 Census, dissemination areas ----------------------------------------

vectors <- c(
  pop             = "v_CA06_1",     # population, 100% data
  dwellings_tenure = "v_CA06_101",  # occupied private dwellings by tenure (20%)
  owned           = "v_CA06_102",
  rented          = "v_CA06_103",
  median_hh_income = "v_CA06_2000", # median household income, all households (20%)
  commuters       = "v_CA06_1100",  # employed labour force by commute mode (20%)
  car_driver      = "v_CA06_1101",
  car_passenger   = "v_CA06_1102",
  transit         = "v_CA06_1103",
  walked          = "v_CA06_1104",
  bicycle         = "v_CA06_1105"
)
census <- get_census("CA06", regions = list(CD = "2466"), vectors = vectors,
                     level = "DA", geo_format = "sf", labels = "short",
                     use_cache = FALSE)
census <- census[, c("GeoUID", "Area (sq km)", names(vectors))]
names(census)[names(census) == "Area (sq km)"] <- "area_sq_km"
st_write(census, census_path, delete_dsn = TRUE, quiet = TRUE)
message("Saved ", census_path, " (", nrow(census), " DAs)")
