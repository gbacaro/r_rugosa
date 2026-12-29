# Reconcile provider records with the analysis cells using the archived download.
download_occurrences <- function() {
  archive <- "cache/gbif.zip"
  dir.create("cache", showWarnings = FALSE)
  if (!file.exists(archive)) {
    info <- jsonlite::fromJSON("https://api.datacite.org/dois/10.15468/dl.4sk5c7")
    url <- info$data$attributes$url
    key <- sub("/+$", "", url)
    key <- basename(key)
    if (length(key) != 1L || !grepl("^[0-9]+-[0-9]+$", key)) {
      stop("Cannot resolve GBIF download. Save the ZIP from https://doi.org/10.15468/dl.4sk5c7 as cache/gbif.zip.")
    }
    source <- paste0("https://api.gbif.org/v1/occurrence/download/request/", key, ".zip")
    tmp <- tempfile(tmpdir = "cache")
    download.file(source, tmp, mode = "wb")
    stopifnot(file.rename(tmp, archive))
  }
  files <- unzip(archive, list = TRUE)$Name
  member <- grep("(^|/)occurrence[.]txt$", files, value = TRUE)
  if (!length(member)) member <- grep("[.]csv$", files, value = TRUE, ignore.case = TRUE)
  stopifnot(length(member) == 1)
  path <- unzip(archive, files = member, exdir = "cache/occurrences", junkpaths = TRUE)
  fields <- c("gbifID", "decimalLongitude", "decimalLatitude", "countryCode", "basisOfRecord",
              "coordinateUncertaintyInMeters", "datasetKey", "publishingOrgKey")
  hdr <- names(data.table::fread(path, sep = "\t", nrows = 0))
  keep <- hdr[match(tolower(fields), tolower(hdr))]
  if (anyNA(keep)) stop("Unexpected columns in the archived occurrence table.")
  raw <- data.table::fread(path, sep = "\t", select = keep, colClasses = "character",
                           data.table = FALSE, na.strings = c("", "NA"))[keep]
  names(raw) <- c("gbif_id","longitude","latitude","country_code","basis","uncertainty","dataset","publisher")
  raw$longitude <- as.numeric(raw$longitude)
  raw$latitude <- as.numeric(raw$latitude)
  raw$uncertainty <- as.numeric(raw$uncertainty)
  raw
}
# CoordinateCleaner uses TRUE to indicate a pass. The archive uses 1 for a flag.
flag_columns <- c(invalid = ".val", equal_coordinates = ".equ", zero_coordinates = ".zer",
                  capital = ".cap", centroid = ".cen", sea = ".sea", gbif_office = ".gbf",
                  institution = ".inst", any_flag = ".summary")
extract_flags <- function(checked) {
  missing <- setdiff(unname(flag_columns), names(checked))
  if (length(missing)) stop("Missing CoordinateCleaner fields: ", paste(missing, collapse = ", "))
  flags <- as.data.frame(lapply(flag_columns, function(field) {
    x <- checked[[field]]
    if (!is.logical(x) || anyNA(x)) stop("Invalid CoordinateCleaner field: ", field)
    as.integer(!x)
  }))
  stopifnot(all(flags$any_flag == (rowSums(flags[setdiff(names(flags), "any_flag")]) > 0)))
  flags
}
check_coordinates <- function(records) {
  ref <- read_data("diagnostics/coordinate_flags.csv.gz")
  idx <- match(ref$gbif_id, records$gbif_id)
  stopifnot(!anyNA(idx), !anyDuplicated(records$gbif_id))
  points <- records[idx, c("gbif_id", "longitude", "latitude")]
  points$species <- "Rosa rugosa"
  checked <- CoordinateCleaner::clean_coordinates(
    x = points, lon = "longitude", lat = "latitude", species = "species",
    tests = c("capitals", "centroids", "equal", "gbif", "institutions", "seas", "zeros"),
    value = "spatialvalid")
  stopifnot(identical(checked$gbif_id, ref$gbif_id))
  flags <- extract_flags(checked)
  changed <- rowSums(flags != ref[names(flags)]) > 0
  save_csv(data.frame(ref[c("region", "gbif_id")], flags, differs_from_archive = changed),
           "output/sources/coordinate_flags.csv")
  if (any(changed)) warning(sum(changed), " coordinate diagnostics differ from the archive.")
}
screen_records <- function(raw) {
  basis <- toupper(gsub("[^A-Za-z]", "", raw$basis))
  keep <- basis %in% c("HUMANOBSERVATION", "OBSERVATION", "PRESERVEDSPECIMEN") &
    is.finite(raw$longitude) & abs(raw$longitude) <= 180 &
    is.finite(raw$latitude) & abs(raw$latitude) <= 90 &
    (is.na(raw$uncertainty) | raw$uncertainty <= 5000)
  x <- raw[keep, ]
  location <- paste(round(x$longitude, 5), round(x$latitude, 5), sep = "_")
  rank <- order(location, ifelse(is.na(x$uncertainty), Inf, x$uncertainty), x$gbif_id)
  x[rank[!duplicated(location[rank])], ]
}
european_belt <- function() {
  bbox <- sf::st_bbox(c(xmin = -15, ymin = 30, xmax = 45, ymax = 72), crs = sf::st_crs(4326))
  land <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
  coast <- rnaturalearth::ne_coastline(scale = "medium", returnclass = "sf")
  land <- sf::st_make_valid(suppressWarnings(sf::st_crop(land, bbox)))
  coast <- suppressWarnings(sf::st_crop(coast, bbox))
  eu <- land[which(land$continent == "Europe"), ]
  stopifnot(all(c("france", "norway") %in% tolower(eu$name_long)))
  turkey <- land[grepl("Turkey|Türkiye", land$name_long, ignore.case = TRUE), ]
  parts <- suppressWarnings(sf::st_cast(sf::st_geometry(turkey), "POLYGON"))
  edirne <- sf::st_sfc(sf::st_point(c(26.55, 41.67)), crs = 4326)
  thrace <- parts[lengths(sf::st_intersects(parts, edirne)) > 0]
  stopifnot(length(thrace) == 1)
  region <- sf::st_union(c(sf::st_geometry(sf::st_transform(eu, 3035)), sf::st_transform(thrace, 3035)))
  shore <- sf::st_union(sf::st_geometry(sf::st_transform(coast, 3035)))
  belt <- sf::st_make_valid(sf::st_intersection(region, sf::st_buffer(shore, 1000)))
  belt <- suppressWarnings(sf::st_collection_extract(belt, "POLYGON"))
  list(belt = sf::st_transform(sf::st_sf(geometry = belt), 4326), thrace = thrace,
       countries = union(setdiff(eu$iso_a2, c("", "-99", "TR", "CY", NA)), c("FR","NO","GB","UK","XK")))
}
metric_points <- function(d) {
  sf::st_transform(sf::st_as_sf(d, coords = c("longitude", "latitude"), crs = 4326), 3035)
}
match_coastal_cells <- function(a, points) {
  xy <- as.matrix(points[c("longitude", "latitude")])
  valid <- a$grid$cell_id
  grid <- metric_points(a$grid)
  cell <- terra::cellFromXY(a$ref, xy)
  pending <- which(!cell %in% valid)
  dist <- numeric(nrow(points))
  if (length(pending)) {
    loc <- metric_points(points[pending, ])
    nn <- sf::st_nearest_feature(loc, grid)
    dist[pending] <- as.numeric(sf::st_distance(loc, grid[nn, ], by_element = TRUE))
    cell[pending] <- valid[nn]
  }
  points$cell_id <- cell
  points$distance <- dist
  k <- points[dist <= 1500 & !duplicated(points$id), ]
  k <- k[order(k$cell_id, k$source != "GBIF", k$distance, k$id), ]
  selected <- k[!duplicated(k$cell_id), ]
  save_csv(selected[c("id","cell_id","distance")], "output/sources/assignment.csv")
  stopifnot(identical(selected$id, a$records$id), all(selected$cell_id == a$records$cell_id))
  obs <- grid[match(selected$cell_id, valid), ]
  near <- sf::st_nearest_feature(grid, obs)
  metres <- as.numeric(sf::st_distance(grid, obs[near, ], by_element = TRUE))
  pool <- which(metres > 1000 & !valid %in% selected$cell_id)
  set.seed(12345)
  background <- valid[sample(pool, 10000, replace = FALSE)]
  stopifnot(all(background == a$x$cell_id[a$x$pa == 0]))
  save_csv(data.frame(cell_id = background), "output/sources/background.csv")
}
audit_sources <- function(a) {
  raw <- download_occurrences()
  ids <- read_data("spatial/screened_ids.csv.gz")
  test <- screen_records(raw)
  save_csv(data.frame(archived = nrow(ids), screened = nrow(test),
                      shared = length(intersect(test$gbif_id, ids$gbif_id))),
           "output/sources/screening.csv")
  if (!setequal(test$gbif_id, ids$gbif_id)) {
    warning("The screening differs from the archived identifier set. Inspect output/sources/screening.csv.")
  }
  # The archived identifiers determine membership independently of package versions.
  pos <- match(ids$gbif_id, raw$gbif_id)
  stopifnot(!anyNA(pos))
  src <- raw[pos, ]
  geography <- european_belt()
  sf::st_write(geography$belt, "output/sources/coastal_belt.gpkg", delete_layer = TRUE, quiet = TRUE)
  country <- src$country_code %in% geography$countries
  tr <- which(src$country_code == "TR")
  if (length(tr)) {
    z <- sf::st_as_sf(src[tr, ], coords = c("longitude","latitude"), crs = 4326)
    country[tr] <- lengths(sf::st_intersects(z, geography$thrace)) > 0
  }
  spatial <- country & src$longitude >= -15 & src$longitude <= 45 & src$latitude >= 30 & src$latitude <= 72
  if (any(spatial != (ids$europe_candidate == 1))) warning("Natural Earth country assignments differ from the study grid.")
  eu <- src[ids$europe_candidate == 1, ]
  gb <- data.frame(id = paste0("GBIF_", eu$gbif_id), source = "GBIF",
                   longitude = eu$longitude, latitude = eu$latitude)
  b <- read_data("brussa.csv")
  br <- data.frame(id = b$id, source = "Brussa_field", longitude = b$original_longitude,
                   latitude = b$original_latitude)
  match_coastal_cells(a, rbind(gb, br))
  euro <- sub("^GBIF_", "", a$records$id[startsWith(a$records$id, "GBIF_")])
  ix <- match(c(euro, as.character(a$native$gbif_id)), raw$gbif_id)
  stopifnot(!anyNA(ix))
  record <- raw[ix, ]
  check_coordinates(record)
  group <- c(rep("invaded", length(euro)), rep("native", nrow(a$native)))
  providers <- aggregate(list(cells = rep(1, nrow(record))),
    list(region = group, dataset = record$dataset, publisher = record$publisher), sum)
  save_csv(providers, "output/sources/providers.csv")
  key <- paste(providers$region, providers$dataset, providers$publisher)
  reference <- paste(a$s1$range_status, a$s1$dataset_key, a$s1$publishing_org_key)
  stopifnot(setequal(reference, key), all(providers$cells[match(reference, key)] == a$s1$N_representative_GBIF_cells))
}
