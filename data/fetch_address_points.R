# Download the City's address points (Adresse ponctuelle) and save a reduced
# copy in data/raw/address_points.csv (Git LFS), the property universe for the
# address-level panel built by data/clean_address_panel.R.
#
# Source: https://donnees.montreal.ca/dataset/adresses-ponctuelles (CSV, about
# 35 MB, 346k civic numbers or ranges for the agglomeration, snapshot of
# 2020-12-17). Reduction:
#   - columns: the point id, the street name parts, the civic range and the
#     MTM zone 8 coordinates (EPSG:32188, the project CRS);
#   - rows: points in the City of Montreal, where building permits are
#     recorded: the nearest geobase segment lies in a City borough on either
#     side (ARR_GCH / ARR_DRT not "N/A"). Points in the other municipalities
#     (Westmount, Mont-Royal, Dorval, ...) are dropped.
#
# Run from the repository root, then update data/raw/SHA256SUMS.txt:
#   Rscript data/fetch_address_points.R

suppressPackageStartupMessages({
  library(sf)
  library(data.table)
})

raw_dir  <- file.path("data", "raw")
out_path <- file.path(raw_dir, "address_points.csv")
url <- paste0("https://donnees.montreal.ca/dataset/63317d72-426e-41fa-bfef-b0f28bb06ce1/",
              "resource/fed5fd02-5535-458e-b13f-66e7a31a6d78/download/adresses.csv")
crs_metric <- 32188

tmp <- tempfile(fileext = ".csv")
on.exit(unlink(tmp))
# The portal refuses requests without a browser user agent.
options(HTTPUserAgent = "Mozilla/5.0", timeout = max(600, getOption("timeout")))
download.file(url, tmp, mode = "wb", quiet = TRUE)
a <- fread(tmp, encoding = "UTF-8",
           select = c("ID_ADRESSE", "LIEN", "SPECIFIQUE", "GENERIQUE", "ORIENTATION",
                      "ADDR_DE", "ADDR_A", "X", "Y"))
stopifnot(!anyDuplicated(a$ID_ADRESSE), all(a$ADDR_DE <= a$ADDR_A))

gb <- st_read(file.path(raw_dir, "geobase.json"), quiet = TRUE) |> st_transform(crs_metric)
pts <- st_as_sf(a[, .(X, Y)], coords = c("X", "Y"), crs = crs_metric)
near <- st_nearest_feature(pts, gb)
in_city <- gb$ARR_GCH[near] != "N/A" | gb$ARR_DRT[near] != "N/A"
a <- a[in_city]
a[, ORIENTATION := fifelse(ORIENTATION == "X", "", ORIENTATION)]  # X = no direction

fwrite(a, out_path)
message(sprintf("Saved %s: %s of %s address points in the City of Montreal (downloaded %s)",
                out_path, format(nrow(a), big.mark = ","),
                format(length(in_city), big.mark = ","), Sys.Date()))
