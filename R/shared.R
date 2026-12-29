predictors <- c("bio3", "bio8", "bio9", "bio15", "bio18", "gsl", "gst")
variables <- c("bio3", "bio8", "bio9", "bio10", "bio15", "bio18", "bio19", "fcf", "gsl", "gst")
algorithms <- c("GLM", "GAM", "RF", "MAXNET", "ENSEMBLE")
ssp_name <- c(ssp126 = "SSP1-2.6", ssp585 = "SSP5-8.5")
band_names <- c("<40 N", "40-45 N", "45-50 N", "50-55 N", "55-60 N", "60-65 N", ">=65 N")
band_id <- function(y) findInterval(y, seq(40, 65, 5)) + 1L
dependencies <- function(mode) {
  deps <- "terra"
  if (mode %in% c("report", "all")) deps <- c(deps, "ggplot2", "maps", "MASS", "scales")
  if (mode %in% c("fit", "project", "all")) {
    deps <- c(deps, "sf", "mgcv", "ranger", "maxnet", "ade4", "ecospat")
  }
  if (mode %in% c("sources", "all")) {
    deps <- c(deps, "sf", "rnaturalearth", "rnaturalearthdata", "jsonlite", "data.table", "CoordinateCleaner")
  }
  unique(deps)
}
check_packages <- function(mode) {
  pkgs <- dependencies(mode)
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Missing R packages: ", paste(missing, collapse = ", "),
         ". Run Rscript setup.R ", mode, " first.")
  }
}
read_data <- function(file) {
  f <- file.path("data", file)
  if (!file.exists(f)) stop("Missing study file: ", f)
  types <- if (file %in% c("spatial/screened_ids.csv.gz", "niche/asia_records.csv",
                            "diagnostics/coordinate_flags.csv.gz")) c(gbif_id = "character") else NA
  read.csv(f, check.names = FALSE, na.strings = c("", "NA"), encoding = "UTF-8", colClasses = types)
}
save_csv <- function(d, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(d, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
assert_close <- function(x, y, tolerance, detail) {
  if (length(x) != length(y) || any(!is.finite(x)) || any(!is.finite(y)) ||
      any(abs(x - y) > tolerance)) stop("Check failed: ", detail)
}
load_study <- function() {
  s <- read_data("scenarios.csv")
  grid <- read_data("spatial/cells.csv.gz")
  ref <- terra::rast("data/spatial/current.tif")
  coords <- terra::xyFromCell(ref, grid$cell_id)
  grid$longitude <- coords[, 1]
  grid$latitude <- coords[, 2]
  grid$land_km2 <- grid$land_fraction * grid$full_cell_km2
  grid$band <- band_id(grid$latitude)
  grid$current <- terra::values(ref, mat = FALSE)[grid$cell_id]
  list(x = read_data("calibration.csv.gz"), records = read_data("europe_records.csv.gz"),
       native = read_data("niche/asia_records.csv"), s1 = read_data("Supplementary_Data_S1.csv"),
       sc = s, grid = grid, ref = ref, cv = read_data("diagnostics/validation.csv"),
       transfer = read_data("spatial/transfer.csv.gz"), surface_dir = "data/projections",
       spread = read_data("diagnostics/algorithm_dispersion.csv"),
       support = read_data("diagnostics/climate_support.csv"),
       native_cv = read_data("diagnostics/native_validation.csv"),
       permutations = read_data("diagnostics/permutations.csv"),
       curves = read_data("diagnostics/response_curves.csv"),
       scores = read_data("diagnostics/niche_scores.csv.gz"),
       niche = benchmark("niche"))
}
validate_study <- function(a) {
  x <- a$x
  grid <- a$grid
  pres <- x[x$pa == 1, ]
  stopifnot(nrow(x) == 22493, nrow(pres) == 12493, sum(x$pa == 0) == 10000,
            sum(x$source == "GBIF") == 12489, sum(x$source == "Brussa_field") == 4,
            !anyDuplicated(x$cell_id), all(x$fold %in% 1:5), length(unique(x$fold)) == 5,
            all(is.finite(as.matrix(x[predictors]))), nrow(a$native) == 323,
            !anyDuplicated(a$native$gbif_id), nrow(grid) == 230964,
            all(is.finite(grid$current)), all(grid$current >= 0 & grid$current <= 1),
            all(grid$land_fraction >= 0 & grid$land_fraction <= 1),
            !is.unsorted(grid$cell_id, strictly = TRUE),
            identical(grid$cell_id, a$transfer$cell_id),
            identical(pres$cell_id, a$records$cell_id),
            all(a$records$snap_distance_m <= 1500),
            nrow(a$cv) == 75, sum(is.finite(a$cv$Boyce)) == 25,
            !anyDuplicated(a$cv[c("fold","algorithm","buffer_km")]),
            all(a$cv$buffer_km[is.finite(a$cv$Boyce)] == 800),
            all(table(a$sc$gcm, a$sc$ssp, a$sc$period) == 1),
            length(unique(a$sc$gcm)) == 5, setequal(a$sc$ssp, names(ssp_name)),
            nrow(a$sc) == 20, !anyDuplicated(a$sc$file),
            all(file.exists(file.path("data/projections", a$sc$file))))
  i <- match(x$cell_id, grid$cell_id)
  assert_close(grid$longitude[i], x$longitude, 1e-8, "calibration longitudes")
  assert_close(grid$latitude[i], x$latitude, 1e-8, "calibration latitudes")
  counts <- tapply(a$s1$N_representative_GBIF_cells, a$s1$range_status, sum)
  stopifnot(counts["native"] == 323, counts["invaded"] == 12489)
  br <- read_data("brussa.csv")
  stopifnot(nrow(br) == 7, setequal(br$cell_id, x$cell_id[x$source == "Brussa_field"]))
  subsets <- read_data("niche/europe_records_10.csv.gz")
  stopifnot(nrow(subsets) == 6158, !anyDuplicated(subsets$cell_id),
            all(subsets$cell_id %in% pres$cell_id))
  assert_close(as.matrix(subsets[predictors]), as.matrix(pres[match(subsets$cell_id, pres$cell_id),
                 predictors]), 1e-8, "common niche predictors")
  flags <- read_data("diagnostics/coordinate_flags.csv.gz")
  europe <- sub("^GBIF_", "", a$records$id[startsWith(a$records$id, "GBIF_")])
  stopifnot(nrow(flags) == 12812, !anyDuplicated(flags$gbif_id),
            setequal(flags$gbif_id[flags$region == "Europe"], europe),
            setequal(flags$gbif_id[flags$region == "East Asia"], a$native$gbif_id),
            all(flags$any_flag == (rowSums(flags[3:10]) > 0)))
  save_csv(aggregate(flags[3:11], list(region = flags$region), sum), "output/coordinate_flag_counts.csv")
  message("Validated calibration cells, source totals, spatial folds and scenario inventory.")
}
# A full run uses the newly fitted outputs at every downstream stage.
use_fitted_results <- function(a) {
  result <- function(x) read.csv(file.path("output", x), check.names = FALSE)
  a$surface_dir <- "output/projections"
  a$ref <- terra::rast(file.path(a$surface_dir, "current.tif"))
  a$grid$current <- grid_values(a$ref, a$grid$cell_id)
  a$transfer <- result("projections/transfer.csv")
  a$spread <- result("projections/algorithm_dispersion.csv")
  a$support <- result("projections/climate_support.csv")
  a$cv <- result("fit/validation.csv")
  a$native_cv <- result("fit/native_validation.csv")
  a$native_cv$AUC <- a$native_cv$auc
  a$native_cv$TSS <- a$native_cv$tss
  a$permutations <- result("fit/permutations.csv")
  a$curves <- result("fit/response_curves.csv")
  dictionary <- read_data("predictors.csv")
  a$curves$Variable <- dictionary$Variable_name[match(a$curves$Variable, dictionary$Variable)]
  a$niche <- result("fit/niche.csv")
  a$scores <- result("fit/niche_scores_7.csv")
  a
}
