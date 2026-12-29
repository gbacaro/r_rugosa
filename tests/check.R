# Test table production without external data services or fitted model objects.
source("R/shared.R")
source("R/tables.R")
source("R/models.R")
source("R/projections.R")
source("R/sources.R")
source("R/niche.R")
source("R/figures.R")
dir.create("output", showWarnings = FALSE)
a <- load_study()
validate_study(a)
flags <- read_data("diagnostics/coordinate_flags.csv.gz")
eu <- flags[flags$region == "Europe", ]
stopifnot(sum(eu$any_flag) == 4299, sum(eu$sea) == 4105,
          sum(eu$capital + eu$centroid + eu$institution > 0) == 285,
          sum(flags$any_flag[flags$region == "East Asia"]) == 98)
# Test the conversion from pass indicators and reject incomplete diagnostic output.
checks <- setNames(lapply(flags[names(flag_columns)], function(z) z == 0L), unname(flag_columns))
stopifnot(identical(extract_flags(checks), flags[names(flag_columns)]))
checks$.cap <- NULL
stopifnot(inherits(try(extract_flags(checks), silent = TRUE), "try-error"))
message("Coordinate flag identities, counts and missing-field checks passed.")
stopifnot(identical(band_id(c(39, 40, 45, 50, 55, 60, 65)), 1:7))
stopifnot(auc(c(0, 0, 1, 1), c(.1, .2, .8, .9)) == 1)
stopifnot(auc(c(0, 1), c(.5, .5)) == .5)
locations <- metric_points(a$x)
stopifnot(all(europe_folds(a$x, locations) == a$x$fold))
asia <- native_sample(a)
stopifnot(nrow(asia) == 10323, all(asia$fold %in% 1:5))
for (fold in 1:5) {
  n <- a$native_cv[a$native_cv$algorithm == "ENSEMBLE" & a$native_cv$fold == fold, ]
  n1 <- sum(asia$pa[asia$fold == fold])
  near_integer <- n1 * n$sensitivity
  stopifnot(abs(near_integer - round(near_integer)) < 1e-7)
}
stopifnot(nrow(a$permutations) == 1750, nrow(a$curves) == 160)
stopifnot(nrow(a$scores) == nrow(a$native) + nrow(a$records))
message("Spatial assignments and statistical checks passed.")

# Rebuild the PCA axes using the two background samples as active observations.
for (k in c(7L, 10L)) {
  vars <- if (k == 7L) predictors else variables
  bg <- do.call(rbind, lapply(c("asia", "europe"), function(area) {
    read_data(sprintf("niche/%s_background_%d.csv.gz", area, k))[vars]
  }))
  ref <- a$niche[a$niche$predictors == k, ]
  stopifnot(nrow(bg) == 60000L, all(is.finite(as.matrix(bg))))
  axis <- eigen(cor(bg), symmetric = TRUE)
  assert_close(100 * axis$values[1:2] / sum(axis$values), c(ref$PC1_pct, ref$PC2_pct),
               1e-7, paste(k, "predictors, explained variance"))
  if (k == 7L) {
    records <- rbind(a$native[vars], a$x[a$x$pa == 1, vars])
    sigma <- vapply(bg, sd, numeric(1)) * sqrt((nrow(bg) - 1) / nrow(bg))
    scores <- scale(as.matrix(records), center = colMeans(bg), scale = sigma) %*% axis$vectors[, 1:2]
    reference <- as.matrix(a$scores[c("PC1", "PC2")])
    # The sign of an eigenvector is arbitrary across linear algebra libraries.
    direction <- sign(colSums(scores * reference))
    assert_close(sweep(scores, 2, direction, "*"), reference, 1e-6, "Occurrence PCA scores")
  }
}
message("Both PCA solutions and the occurrence scores agree with the archive.")

# A binomial GLM provides a quick check on all spatial splits and cut-offs.
x <- a$x
for (f in 1:5) {
  test <- which(x$fold == f)
  other <- which(x$fold != f)
  focal <- locations[test[x$pa[test] == 1], ]
  nn <- sf::st_nearest_feature(locations[other, ], focal)
  distance <- as.numeric(sf::st_distance(locations[other, ], focal[nn, ], by_element = TRUE))
  for (buffer in c(0, 400, 800)) {
    train <- if (buffer == 0) other else other[distance > buffer * 1000]
    ref <- a$cv[a$cv$algorithm == "GLM" & a$cv$fold == f & a$cv$buffer_km == buffer, ]
    stopifnot(nrow(ref) == 1, length(train) == ref$n_train, length(test) == ref$n_test,
              sum(x$pa[train]) == ref$n_train_presence)
    scaler <- list(mu = colMeans(x[train, predictors]), sigma = vapply(x[train, predictors], sd, numeric(1)))
    z <- data.frame(pa = x$pa, standardize(x, scaler))
    model <- glm(reformulate(predictors, "pa"), data = z[train, ], family = binomial())
    cut <- youden(z$pa[train], fitted(model))
    pred <- predict(model, z[test, ], type = "response")
    y <- z$pa[test]
    tss <- mean(pred[y == 1] >= cut) - mean(pred[y == 0] >= cut)
    assert_close(c(auc(y, pred), cut, tss), c(ref$auc, ref$training_threshold, ref$tss),
                 1e-6, paste("GLM fold", f, "buffer", buffer))
  }
}
message("GLM predictions match the held-out metrics in all 15 spatial splits.")
