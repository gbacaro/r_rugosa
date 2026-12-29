# CHELSA 2.1 climatic normals. Read the geographic window before extracting cells.
climate_urls <- function(v, scenario = NULL) {
  roots <- c("https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies",
             "https://os.zhdk.cloud.switch.ch/envicloud/chelsa/chelsa_V2/GLOBAL/climatologies")
  if (is.null(scenario)) {
    return(sprintf("%s/1981-2010/bio/CHELSA_%s_1981-2010_V.2.1.tif", roots, v))
  }
  gcm <- scenario$gcm
  period <- scenario$period
  ssp <- scenario$ssp
  file <- sprintf("CHELSA_%s_%s_%s_%s_V.2.1.tif", v, period, tolower(gcm), ssp)
  file.path(rep(roots, each = 2), period, c(gcm, tolower(gcm)), ssp, "bio", file, fsep = "/")
}
climate_layer <- function(v, scenario = NULL) {
  urls <- climate_urls(v, scenario)
  local <- file.path("cache/chelsa", basename(urls[1]))
  if (!file.exists(local)) {
    dir.create(dirname(local), recursive = TRUE, showWarnings = FALSE)
    tmp <- tempfile(tmpdir = dirname(local), fileext = ".tif")
    for (url in urls) {
      ok <- tryCatch({
        sf::gdal_utils("translate", paste0("/vsicurl/", url), tmp,
          options = c("-projwin", "-15.1", "72.1", "45.1", "29.9", "-co", "COMPRESS=LZW",
                      "-co", "TILED=YES"), quiet = TRUE)
        layer <- terra::rast(tmp)
        terra::nlyr(layer) == 1 && terra::ncell(layer) > 1000000
      }, error = function(e) FALSE)
      if (ok && file.rename(tmp, local)) break
      if (file.exists(tmp)) unlink(tmp)
    }
  }
  if (!file.exists(local)) stop("Unable to read ", urls[1], ". Place the original layer in ", local)
  terra::rast(local)
}
extract_climate <- function(xy, vars = predictors, scenario = NULL) {
  result <- lapply(vars, function(v) {
    layer <- climate_layer(v, scenario)
    values <- terra::extract(layer, xy)[[1]]
    # Match the single-precision stacks used for modelling.
    readBin(writeBin(as.double(values), raw(), size = 4), "double", n = length(values), size = 4)
  })
  names(result) <- vars
  as.data.frame(result)
}
climate_diagnostics <- function(x) {
  z <- as.matrix(x[predictors])
  presence <- z[x$pa == 1, , drop = FALSE]
  mu <- colMeans(z)
  sigma <- apply(z, 2, sd)
  scale_x <- function(x) sweep(sweep(x, 2, mu, "-"), 2, sigma, "/")
  scaled <- scale_x(z)
  covariance <- cov(scaled)
  dist2 <- function(s) mahalanobis(s, center = rep(0, ncol(z)), cov = covariance)
  limit <- unname(quantile(dist2(scaled), .99))
  outside <- function(m, ref) {
    rowSums(sweep(m, 2, apply(ref, 2, min), "<") | sweep(m, 2, apply(ref, 2, max), ">")) > 0
  }
  function(data, band, id, gcm, pathway, period) {
    u <- as.matrix(data[predictors])
    full <- outside(u, z)
    occupied <- outside(u, presence)
    high <- dist2(scale_x(u)) > limit
    bind_rows(lapply(seq_along(band_names), function(j) {
      k <- band == j
      data.frame(scenario_id = id, GCM = gcm, SSP = pathway, period = period,
        latitude_band = band_names[j], n_cells = sum(k),
        pct_outside_full_calibration_univariate = 100 * mean(full[k]),
        pct_outside_presence_envelope_univariate = 100 * mean(occupied[k]),
        pct_joint_distance_above_training_p99 = 100 * mean(high[k]))
    }))
  }
}
write_surface <- function(a, name, value, delta = NULL) {
  surface <- function(v) {
    y <- rep(NA_real_, terra::ncell(a$ref))
    y[a$grid$cell_id] <- v
    terra::setValues(terra::rast(a$ref), y)
  }
  r <- surface(value)
  names(r) <- "suitability"
  if (!is.null(delta)) {
    change <- surface(delta)
    names(change) <- "change"
    r <- c(r, change)
  }
  terra::writeRaster(r, file.path("output/projections", name), overwrite = TRUE,
                     wopt = list(datatype = "FLT4S", gdal = c("COMPRESS=DEFLATE", "TILED=YES")))
}
dispersion <- function(pred, id) {
  spread <- apply(pred[, 1:4], 1, sd)
  data.frame(scenario_id = id, Mean_algorithm_SD = mean(spread),
             Mean_algorithm_CV = mean(spread / pmax(pred[, "ENSEMBLE"], 1e-8)))
}
project_models <- function(a) {
  if (!file.exists("output/fit/models.rds")) stop("Run Rscript run.R fit before project.")
  fit <- readRDS("output/fit/models.rds")
  dir.create("output/projections", showWarnings = FALSE, recursive = TRUE)
  g <- a$grid
  cell <- g$cell_id
  belt_path <- "output/sources/coastal_belt.gpkg"
  # If geometry has been reconstructed, also check cells outside the retained footprint.
  if (file.exists(belt_path)) {
    belt <- terra::vect(belt_path)
    coverage <- terra::rasterize(belt, a$ref, field = 1, background = NA, touches = TRUE)
    all_cells <- which(is.finite(terra::values(coverage, mat = FALSE)))
    share <- terra::rasterize(belt, a$ref, field = 1, cover = TRUE, background = 0)
    fraction <- terra::values(share, mat = FALSE)[cell]
    save_csv(data.frame(cell_id = cell, land_fraction = fraction), "output/projections/land_fraction.csv")
    if (!all(cell %in% all_cells)) warning("Coastline intersection differs from the archived footprint.")
    cell <- sort(union(cell, all_cells))
  }
  xy <- terra::xyFromCell(a$ref, cell)
  keep <- match(g$cell_id, cell)
  current <- extract_climate(xy, variables)
  complete <- complete.cases(current[predictors])
  stopifnot(all(complete[keep]))
  current <- current[keep, ]
  x <- a$x
  rows <- match(x$cell_id, g$cell_id)
  assert_close(as.matrix(current[rows, predictors]), as.matrix(x[predictors]), 1e-5,
               "CHELSA present-day values at calibration cells")
  for (k in c(7L, 10L)) {
    v <- if (k == 7) predictors else variables
    pool <- which(complete.cases(current[v]))
    set.seed(if (k == 7) 12346L else 12356L)
    idx <- sample(pool, 30000L, replace = FALSE)
    bg <- read_data(sprintf("niche/europe_background_%d.csv.gz", k))
    assert_close(as.matrix(current[idx, v]), as.matrix(bg[v]), 1e-5, "European niche background")
    save_csv(data.frame(cell_id = g$cell_id[idx]), sprintf("output/projections/background_%d.csv", k))
  }
  current <- current[predictors]
  pred <- predict_ensemble(fit$europe, current)
  baseline <- pred[, "ENSEMBLE"]
  write_surface(a, "current.tif", baseline)
  transfer <- predict_ensemble(fit$asia, current)[, "ENSEMBLE"]
  outside <- Reduce("|", lapply(predictors, function(v) {
    r <- fit$native_ranges[[v]]
    current[[v]] < r[1] | current[[v]] > r[2]
  }))
  save_csv(data.frame(cell_id = g$cell_id, European_suitability = baseline,
                      Native_trained_suitability = transfer, Outside_native_range = outside),
           "output/projections/transfer.csv")
  diagnostics <- climate_diagnostics(x)
  support <- list(diagnostics(current, g$band, "CURRENT", "Observed baseline", "Current", "1981-2010"))
  spread <- list(dispersion(pred, "CURRENT"))
  errors <- data.frame(scenario_id = "CURRENT", mean_absolute_difference = mean(abs(baseline - g$current)))
  for (j in seq_len(nrow(a$sc))) {
    scenario <- a$sc[j, ]
    id <- tools::file_path_sans_ext(scenario$file)
    message("Projecting ", id)
    future <- extract_climate(xy, predictors, scenario)
    complete <- complete & complete.cases(future)
    if (!all(complete[keep])) stop("Incomplete climate coverage: ", id)
    future <- future[keep, ]
    pr <- predict_ensemble(fit$europe, future)
    y <- pr[, "ENSEMBLE"]
    write_surface(a, scenario$file, y, y - baseline)
    raster <- terra::rast(file.path("data/projections", scenario$file))
    ref <- grid_values(raster[[1]], g$cell_id)
    errors <- rbind(errors, data.frame(scenario_id = id, mean_absolute_difference = mean(abs(y - ref))))
    spread[[j + 1L]] <- dispersion(pr, id)
    support[[j + 1L]] <- diagnostics(future, g$band, id, scenario$gcm,
                                     unname(ssp_name[scenario$ssp]), scenario$period)
  }
  save_csv(data.frame(cell_id = cell, complete = complete), "output/projections/domain.csv")
  if (!setequal(cell[complete], g$cell_id)) warning("Complete-case footprint differs from study grid.")
  dispersion_table <- bind_rows(spread)
  dispersion_table$GCM <- c("Observed baseline", a$sc$gcm)
  dispersion_table$SSP <- c("Current", unname(ssp_name[a$sc$ssp]))
  dispersion_table$Period <- c("1981-2010", a$sc$period)
  save_csv(dispersion_table, "output/projections/algorithm_dispersion.csv")
  save_csv(bind_rows(support), "output/projections/climate_support.csv")
  save_csv(summarize_support(bind_rows(support)), "output/projections/TableS8C_climate_support.csv")
  save_csv(errors, "output/projections/comparison.csv")
  if (max(errors$mean_absolute_difference) > 1e-5) warning("Review output/projections/comparison.csv.")
}
