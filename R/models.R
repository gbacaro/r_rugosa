# Use training-set moments for both training and prediction.
standardize <- function(d, scaler) {
  as.data.frame(sweep(sweep(as.matrix(d[predictors]), 2, scaler$mu, "-"), 2, scaler$sigma, "/"))
}
fit_ensemble <- function(d, seed) {
  scaler <- list(mu = colMeans(d[predictors]), sigma = vapply(d[predictors], sd, numeric(1)))
  stopifnot(all(scaler$sigma > 0), all(c(0, 1) %in% d$pa))
  z <- standardize(d, scaler)
  train <- data.frame(pa = d$pa, z)
  rf <- train
  rf$pa <- factor(rf$pa, levels = c(0, 1))
  linear <- reformulate(predictors, "pa")
  s <- mgcv::s
  smooth <- reformulate(sprintf("s(%s, k = 4)", predictors), "pa")
  models <- list(
    GLM = glm(linear, data = train, family = binomial()),
    GAM = mgcv::gam(smooth, data = train, family = binomial()),
    RF = ranger::ranger(linear, data = rf, probability = TRUE, num.trees = 500,
                        importance = "impurity", num.threads = 1, seed = as.integer(seed)),
    MAXNET = maxnet::maxnet(p = train$pa, data = z,
                            f = maxnet::maxnet.formula(train$pa, z, classes = "lq"))
  )
  list(models = models, scaler = scaler)
}
predict_ensemble <- function(fit, d) {
  m <- fit$models
  pr <- matrix(NA_real_, nrow(d), 4, dimnames = list(NULL, algorithms[1:4]))
  for (start in seq(1, nrow(d), by = 25000L)) {
    i <- start:min(nrow(d), start + 24999L)
    z <- standardize(d[i, , drop = FALSE], fit$scaler)
    pr[i, "GLM"] <- predict(m$GLM, newdata = z, type = "response")
    pr[i, "GAM"] <- predict(m$GAM, newdata = z, type = "response")
    pr[i, "RF"] <- predict(m$RF, data = z, num.threads = 1)$predictions[, "1"]
    pr[i, "MAXNET"] <- predict(m$MAXNET, newdata = z, type = "cloglog", clamp = TRUE)
  }
  stopifnot(all(is.finite(pr)), all(pr >= 0 & pr <= 1))
  cbind(pr, ENSEMBLE = rowMeans(pr))
}
europe_folds <- function(x, points) {
  block <- floor(sf::st_coordinates(points) / 200000)
  angle <- 70 * pi / 180
  position <- round(drop((block + 0.5) %*% c(cos(angle), sin(angle))) * 200000, 3)
  totals <- aggregate(list(n = x$pa), list(position = position), sum)
  totals <- totals[order(totals$position), ]
  cum <- cumsum(totals$n)
  last <- 0L
  cuts <- numeric(4)
  for (k in 1:4) {
    candidates <- seq.int(last + 1L, nrow(totals) - (5L - k))
    last <- candidates[which.min(abs(cum[candidates] - sum(x$pa) * k / 5))]
    cuts[k] <- totals$position[last]
  }
  findInterval(position, cuts) + 1L
}
# The transfer experiment uses a separate 150-km grid in an Asian equal-area projection.
native_sample <- function(a) {
  bg <- read_data("niche/asia_background_7.csv.gz")
  set.seed(12345)
  rows <- sample(seq_len(nrow(bg)), 10000)
  cols <- c("longitude", "latitude", predictors)
  x <- rbind(data.frame(pa = 1L, a$native[cols]), data.frame(pa = 0L, bg[rows, cols]))
  xy <- sf::st_as_sf(x, coords = cols[1:2], crs = 4326)
  xy <- sf::st_transform(xy, "+proj=laea +lat_0=44 +lon_0=137 +datum=WGS84 +units=m +no_defs")
  b <- floor(sf::st_coordinates(xy) / 150000)
  id <- paste(b[, 1], b[, 2], sep = "_")
  set.seed(12345)
  blocks <- sample(unique(id))
  n <- vapply(blocks, function(k) sum(x$pa[id == k] == 1), integer(1))
  n_pres <- n_bg <- numeric(5)
  x$fold <- 0L
  for (k in blocks[order(-n)]) {
    j <- which.min(n_pres / sum(x$pa == 1) + n_bg / sum(x$pa == 0))
    x$fold[id == k] <- j
    n_pres[j] <- n_pres[j] + sum(x$pa[id == k] == 1)
    n_bg[j] <- n_bg[j] + sum(x$pa[id == k] == 0)
  }
  x
}
auc <- function(y, pred) {
  a <- sum(y == 1)
  b <- sum(y == 0)
  stopifnot(a > 0, b > 0)
  (sum(rank(pred, ties.method = "average")[y == 1]) - a * (a + 1) / 2) / (a * b)
}
youden <- function(y, pred) {
  cuts <- unique(as.numeric(quantile(pred, seq(0, 1, length.out = 501))))
  tss <- vapply(cuts, function(t) mean(pred[y == 1] >= t) - mean(pred[y == 0] >= t), numeric(1))
  cuts[which.max(tss)]
}
score_fold <- function(x, train, test, f, buffer, model, base) {
  fitted <- predict_ensemble(model, x[train, ])
  y <- x$pa[test]
  bind_rows(lapply(algorithms, function(algo) {
    p <- base[, algo]
    cut <- youden(x$pa[train], fitted[, algo])
    sens <- mean(p[y == 1] >= cut)
    spec <- mean(p[y == 0] < cut)
    boyce <- NA_real_
    if (buffer == 800) {
      b <- ecospat::ecospat.boyce(fit = p, obs = p[y == 1], nclass = 0, PEplot = FALSE)
      stopifnot("cor" %in% names(b), is.finite(b$cor[1]))
      boyce <- b$cor[1]
    }
    data.frame(buffer_km = buffer, fold = f, algorithm = algo, n_train = length(train),
      n_test = length(test), n_train_presence = sum(x$pa[train] == 1),
      n_train_background = sum(x$pa[train] == 0), n_test_presence = sum(y == 1),
      n_test_background = sum(y == 0), auc = auc(y, p), tss = sens + spec - 1,
      training_threshold = cut, sensitivity = sens, specificity = spec, Boyce = boyce)
  }))
}
permutation_loss <- function(model, test, f, baseline) {
  res <- list()
  for (j in seq_along(predictors)) {
    v <- predictors[j]
    for (r in 1:10) {
      set.seed(121000L + f * 1000L + j * 100L + r)
      z <- test
      z[[v]] <- sample(z[[v]])
      pred <- predict_ensemble(model, z)
      res[[length(res) + 1L]] <- data.frame(fold = f, predictor = v, permutation = r,
        algorithm = algorithms, delta_auc = baseline$auc - apply(pred, 2, function(p) auc(test$pa, p)))
    }
  }
  bind_rows(res)
}
partial_dependence <- function(x, fit, imp) {
  top <- imp[imp$algorithm == "ENSEMBLE" & imp$rank <= 4, ]
  set.seed(12345)
  sample_x <- x[sample(seq_len(nrow(x)), 3000), predictors]
  bind_rows(lapply(top$predictor[order(top$rank)], function(v) {
    values <- seq(min(x[[v]]), max(x[[v]]), length.out = 40)
    estimates <- vapply(values, function(item) {
      d <- sample_x
      d[[v]] <- item
      mean(predict_ensemble(fit, d)[, "ENSEMBLE"])
    }, numeric(1))
    data.frame(Variable = v, Value = values, Mean_suitability = estimates)
  }))
}
fit_models <- function(a) {
  x <- a$x
  loc <- sf::st_transform(sf::st_as_sf(x, coords = c("longitude", "latitude"), crs = 4326), 3035)
  stopifnot(all(europe_folds(x, loc) == x$fold))
  cv <- losses <- native_cv <- list()
  asia <- native_sample(a)
  for (f in 1:5) {
    test <- which(x$fold == f)
    other <- which(x$fold != f)
    focal <- loc[test[x$pa[test] == 1], ]
    nn <- sf::st_nearest_feature(loc[other, ], focal)
    distance <- as.numeric(sf::st_distance(loc[other, ], focal[nn, ], by_element = TRUE))
    for (buffer in c(0, 400, 800)) {
      message("European validation fold ", f, ", exclusion distance ", buffer, " km")
      train <- if (buffer == 0) other else other[distance > buffer * 1000]
      expected <- a$cv[a$cv$fold == f & a$cv$buffer_km == buffer, ]
      stopifnot(all(expected$n_train == length(train)), all(expected$n_test == length(test)))
      fit <- fit_ensemble(x[train, ], 12345L + f)
      base <- predict_ensemble(fit, x[test, ])
      fold <- score_fold(x, train, test, f, buffer, fit, base)
      cv[[length(cv) + 1L]] <- fold
      if (buffer == 800) losses[[f]] <- permutation_loss(fit, x[test, ], f, fold)
    }
    te <- which(asia$fold == f)
    tr <- which(asia$fold != f)
    native_fit <- fit_ensemble(asia[tr, ], 12345L + f)
    native_cv[[f]] <- score_fold(asia, tr, te, f, 0, native_fit, predict_ensemble(native_fit, asia[te, ]))
  }
  cv <- bind_rows(cv)
  raw <- bind_rows(losses)
  imp <- importance_table(raw)
  save_csv(cv, "output/fit/validation.csv")
  save_csv(bind_rows(native_cv), "output/fit/native_validation.csv")
  save_csv(raw, "output/fit/permutations.csv")
  save_csv(imp, "output/fit/importance.csv")
  eu <- fit_ensemble(x, 12345L)
  native <- fit_ensemble(asia, 12345L)
  save_csv(partial_dependence(x, eu, imp), "output/fit/response_curves.csv")
  cuts <- cv$training_threshold[cv$buffer_km == 800 & cv$algorithm != "ENSEMBLE"]
  stopifnot(length(cuts) == 20)
  saveRDS(list(europe = eu, asia = native, native_ranges = lapply(asia[predictors], range),
               threshold = mean(cuts)), "output/fit/models.rds")
}
