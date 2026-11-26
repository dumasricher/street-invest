# Street-name and borough keys shared by data/clean_montreal_street_panel.R
# and data/clean_address_panel.R, so permits, geobase segments and address
# points are normalized identically. Needs stringi.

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
