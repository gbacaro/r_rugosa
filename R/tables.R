# Recompute the published summaries from archived cell, fold and permutation data.
bind_rows <- function(x) do.call(rbind, unname(x))
by_rows <- function(d, groups, fun) {
  parts <- split(d, d[groups], drop = TRUE)
  bind_rows(lapply(parts, fun))
}
benchmark <- function(name) read.csv(file.path("results/tables", paste0(name, ".csv")),
                                     check.names = FALSE, encoding = "UTF-8")
summarize_support <- function(d) {
  stopifnot(nrow(d) == 147, all(table(d$scenario_id) == 7),
            !anyDuplicated(d[c("scenario_id", "latitude_band")]))
  metrics <- grep("^pct_", names(d), value = TRUE)
  # Each model has the same grid. Weight by cell count within models.
  z <- by_rows(d, c("SSP", "period"), function(g) {
    pct <- vapply(g[metrics], weighted.mean, numeric(1), w = g$n_cells)
    data.frame(g[1, c("SSP", "period")], as.list(pct), row.names = NULL)
  })
  z[order(z$SSP, z$period), ]
}
latitude_summary <- function(delta, band) {
  positive <- rowSums(delta > 0)
  negative <- rowSums(delta < 0)
  bind_rows(lapply(1:8, function(b) {
    i <- if (b == 8) seq_along(band) else which(band == b)
    data.frame(latitude_band = c(band_names, "All bands")[b], n_cells = length(i),
               mean_delta = mean(delta[i, ]), increase_5_pct = 100 * mean(positive[i] == 5),
               decrease_5_pct = 100 * mean(negative[i] == 5),
               increase_at_least_4_pct = 100 * mean(positive[i] >= 4),
               decrease_at_least_4_pct = 100 * mean(negative[i] >= 4))
  }))
}
# Read one layer at a time to keep memory independent of scenario count.
grid_values <- function(r, cells) {
  v <- terra::values(r, mat = FALSE)
  if (sum(is.finite(v)) != length(cells) || any(!is.finite(v[cells]))) {
    stop("Scenario footprint differs from the coastal grid.")
  }
  v[cells]
}
summarize_surfaces <- function(a, threshold) {
  g <- a$grid
  eligible <- g$current >= threshold
  whole <- sum(g$full_cell_km2)
  strip <- sum(g$land_km2)
  base_whole <- sum(g$full_cell_km2[eligible])
  base_strip <- sum(g$land_km2[eligible])
  sd_cv <- a$spread
  groups <- split(a$sc, paste(a$sc$ssp, a$sc$period))
  base <- sd_cv[sd_cv$SSP == "Current", ]
  general <- list(data.frame(Scenario = "Current", Mean_suitability = mean(g$current),
                             Delta_suitability = 0, Mean_algorithm_SD = base$Mean_algorithm_SD,
                             Mean_algorithm_CV = base$Mean_algorithm_CV, Mean_signed_GCM_consensus = NA_real_))
  area <- change <- values <- maps <- list()
  for (set in groups) {
    pathway <- unname(ssp_name[set$ssp[1]])
    period <- set$period[1]
    label <- paste(pathway, period)
    message("Checking projected cells for ", label)
    stopifnot(nrow(set) == 5)
    delta <- future <- matrix(0, nrow(g), 5)
    for (j in 1:5) {
      m <- set$gcm[j]
      raster <- terra::rast(file.path(a$surface_dir, set$file[j]))
      stopifnot(terra::compareGeom(a$ref, raster[[1]], stopOnError = FALSE),
                terra::nlyr(raster) == 2)
      v <- grid_values(raster[[1]], g$cell_id)
      d <- grid_values(raster[[2]], g$cell_id)
      stopifnot(all(v >= 0 & v <= 1))
      assert_close(v - g$current, d, 2e-7, paste("change layer", set$file[j]))
      future[, j] <- v
      delta[, j] <- d
      t <- sd_cv[sd_cv$GCM == m & sd_cv$SSP == pathway & sd_cv$Period == period, ]
      stopifnot(nrow(t) == 1)
      full <- sum(g$full_cell_km2[v >= threshold])
      land <- sum(g$land_km2[v >= threshold])
      values[[set$file[j]]] <- data.frame(
        GCM = m, SSP = pathway, Period = period, N_cells = nrow(g), Current_mean = mean(g$current),
        Future_mean = mean(v), Delta_mean = mean(d), Mean_algorithm_SD = t$Mean_algorithm_SD,
        Mean_algorithm_CV = t$Mean_algorithm_CV, Full_cell_suitable_km2 = full,
        Full_cell_suitable_pct = 100 * full / whole, Full_cell_delta_km2 = full - base_whole,
        Full_cell_delta_pct = 100 * (full / base_whole - 1), Approx_landward_suitable_km2 = land,
        Approx_landward_suitable_pct = 100 * land / strip, Approx_landward_delta_km2 = land - base_strip,
        Approx_landward_delta_pct = 100 * (land / base_strip - 1))
      area[[set$file[j]]] <- data.frame(
        GCM = m, Scenario = label, Threshold = threshold, Full_cell_domain_km2 = whole,
        Current_full_cell_suitable_km2 = base_whole, Future_full_cell_suitable_km2 = full,
        Full_cell_delta_km2 = full - base_whole, Full_cell_delta_pct = 100 * (full / base_whole - 1),
        Approx_landward_domain_km2 = strip, Current_approx_landward_suitable_km2 = base_strip,
        Future_approx_landward_suitable_km2 = land, Approx_landward_delta_km2 = land - base_strip)
    }
    mean_delta <- rowMeans(delta)
    votes <- rowSums(sign(delta))
    z <- sd_cv[sd_cv$SSP == pathway & sd_cv$Period == period, ]
    general[[label]] <- data.frame(Scenario = label, Mean_suitability = mean(future),
      Delta_suitability = mean(mean_delta), Mean_algorithm_SD = mean(z$Mean_algorithm_SD),
      Mean_algorithm_CV = mean(z$Mean_algorithm_CV), Mean_signed_GCM_consensus = mean(votes))
    change[[label]] <- data.frame(SSP = pathway, Period = period, mean_delta = mean(mean_delta),
      weighted_mean_delta_full_pixel = weighted.mean(mean_delta, g$full_cell_km2))
    maps[[label]] <- data.frame(delta = mean_delta, votes = votes,
                                binary = as.integer(rowMeans(future) >= threshold))
    if (pathway == "SSP5-8.5" && period == "2071-2100") lat <- latitude_summary(delta, g$band)
  }
  list(tables = list(Table3_suitability = bind_rows(general), TableS2AB_projections = bind_rows(values),
                     TableS2C_change = bind_rows(change), TableS4_area = bind_rows(area),
                     TableS8B_latitude = lat), maps = maps)
}
importance_table <- function(d) {
  stopifnot(nrow(d) == 1750, !anyDuplicated(d[c("fold","algorithm","predictor","permutation")]))
  t <- by_rows(d, c("algorithm", "predictor"), function(g) {
    stopifnot(nrow(g) == 50)
    data.frame(algorithm = g$algorithm[1], predictor = g$predictor[1],
               mean_delta_AUC = mean(g$delta_auc), sd_delta_AUC = sd(g$delta_auc))
  })
  t$rank <- ave(-t$mean_delta_AUC, t$algorithm, FUN = function(z) rank(z, ties.method = "min"))
  t[order(t$algorithm, t$predictor), ]
}
validation_tables <- function(cv) {
  main <- cv[cv$buffer_km == 800, ]
  fmt <- function(y) sprintf("%.3f +/- %.3f", mean(y), sd(y))
  metrics <- by_rows(main, "algorithm", function(g) {
    data.frame(Algorithm = g$algorithm[1], AUC_mean_SD = fmt(g$auc), TSS_mean_SD = fmt(g$tss),
               Sensitivity_mean_SD = fmt(g$sensitivity), Specificity_mean_SD = fmt(g$specificity),
               Boyce_mean_SD = fmt(g$Boyce))
  })
  sensitivity <- by_rows(cv, c("algorithm", "buffer_km"), function(g) {
    data.frame(algorithm = g$algorithm[1], buffer_km = g$buffer_km[1], auc = mean(g$auc),
               tss = mean(g$tss), sensitivity = mean(g$sensitivity), specificity = mean(g$specificity),
               auc_sd = sd(g$auc), tss_sd = sd(g$tss))
  })
  list(Table2_validation = metrics,
       TableS3_validation_folds = main[c("fold","algorithm","buffer_km",names(main)[4:ncol(main)])],
       TableS7_buffers = sensitivity[order(sensitivity$algorithm, sensitivity$buffer_km), ])
}
summarize_study <- function(a) {
  x <- a$x
  cv <- a$cv
  cuts <- cv$training_threshold[cv$buffer_km == 800 & cv$algorithm != "ENSEMBLE"]
  stopifnot(length(cuts) == 20)
  s <- summarize_surfaces(a, mean(cuts))
  s$threshold <- mean(cuts)
  t <- c(s$tables, validation_tables(cv))
  t$Table1_observations <- data.frame(
    Component = c("Native coastal occurrences", "European invaded coastal occurrences", "European SDM background"),
    N = c(nrow(a$native), sum(x$pa == 1), sum(x$pa == 0)),
    Note = c("East Asian coastal records", "One representative per cell, including four Brussa cells",
             "Background cells sampled without replacement"))
  # The predictor dictionary is a design input.
  t$TableS1_predictors <- read_data("predictors.csv")
  transfer <- a$transfer
  represented <- !as.logical(transfer$Outside_native_range)
  correlation <- function(k) cor(a$grid$current[k], transfer$Native_trained_suitability[k], method = "spearman")
  native_cv <- a$native_cv
  native_cv <- native_cv[native_cv$algorithm == "ENSEMBLE", ]
  t$TableS5_transfer <- data.frame(
    Metric = c("Native presences", "Native background cells", "Available native folds", "Native ensemble AUC",
               "Native ensemble TSS", "All cell rank correlation", "Within-range rank correlation",
               "Percentage of cells outside native ranges"),
    Value = c(nrow(a$native), 10000, nrow(native_cv), mean(native_cv$AUC), mean(native_cv$TSS),
              correlation(seq_len(nrow(transfer))), correlation(which(represented)), 100 * mean(!represented)))
  t$TableS6_importance <- importance_table(a$permutations)
  geography <- data.frame(country_code = a$records$country_code, source = x$source[x$pa == 1])
  counts <- aggregate(list(N_independent_coastal_cells = rep(1, nrow(geography))), geography, sum)
  counts$Pct_of_European_presences <- 100 * counts$N_independent_coastal_cells / nrow(geography)
  t$TableS8A_geography <- counts[order(-counts$N_independent_coastal_cells, counts$country_code), ]
  t$TableS8C_climate_support <- summarize_support(a$support)
  gbif <- a$s1[a$s1$range_status == "invaded", ]
  n <- table(a$records$dataset_key)
  stopifnot(all(gbif$N_representative_GBIF_cells == as.integer(n[gbif$dataset_key])))
  t$TableS9_providers <- head(gbif[order(-gbif$N_representative_GBIF_cells), -1], 10)
  s$tables <- t
  s
}
save_tables <- function(d, dir) {
  for (name in names(d$tables)) save_csv(d$tables[[name]], file.path(dir, paste0(name, ".csv")))
}
verify_results <- function(d) {
  # Compare every numeric field independently of display order.
  keys <- list(TableS2AB_projections = c("GCM", "SSP", "Period"), TableS4_area = c("GCM", "Scenario"),
               TableS3_validation_folds = c("algorithm", "fold"), TableS6_importance = c("algorithm", "predictor"),
               TableS7_buffers = c("algorithm", "buffer_km"), TableS8A_geography = c("country_code", "source"),
               TableS9_providers = "dataset_key")
  for (nm in names(d$tables)) {
    ref <- benchmark(nm)
    actual <- d$tables[[nm]]
    stopifnot(nrow(ref) == nrow(actual), setequal(names(ref), names(actual)))
    key <- keys[[nm]]
    if (length(key)) {
      index <- function(z) do.call(paste, z[key])
      stopifnot(setequal(index(ref), index(actual)))
      actual <- actual[match(index(ref), index(actual)), ]
    }
    for (col in names(ref)[vapply(ref, is.numeric, logical(1))]) {
      ok <- !is.na(ref[[col]])
      assert_close(actual[[col]][ok], ref[[col]][ok], 1e-6, paste(nm, col))
    }
  }
  assert_close(d$threshold, 0.371941797704686, 1e-10, "training threshold")
  assert_close(d$tables$Table3_suitability$Mean_signed_GCM_consensus[-1],
               as.numeric(benchmark("Table3_suitability")$Mean_signed_GCM_consensus[-1]), 1e-8, "agreement")
  fmt <- d$tables$Table2_validation
  reference <- benchmark("Table2_validation")
  fmt <- fmt[match(reference$Algorithm, fmt$Algorithm), ]
  stopifnot(all(as.matrix(fmt) == as.matrix(reference)))
  message("All numerical table checks passed.")
}
