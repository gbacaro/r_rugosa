# PCA axes are fitted to the pooled environmental backgrounds.
# Occurrences enter as supplementary rows with zero weight.
fit_niche <- function(a) {
  run <- function(k) {
    vars <- if (k == 7) predictors else variables
    offset <- if (k == 7) 0L else 10L
    background <- function(area) {
      f <- sprintf("niche/%s_background_%d.csv.gz", area, k)
      read_data(f)[vars]
    }
    native <- a$native[vars]
    europe <- if (k == 7) a$x[a$x$pa == 1, vars] else read_data("niche/europe_records_10.csv.gz")[vars]
    bn <- background("asia")
    be <- background("europe")
    stopifnot(nrow(bn) == 30000, nrow(be) == 30000)
    sets <- list(native, europe, bn, be)
    dat <- do.call(rbind, sets)
    stopifnot(all(is.finite(as.matrix(dat))))
    counts <- vapply(sets, nrow, integer(1))
    w <- rep(c(0, 0, 1 / 60000, 1 / 60000), counts)
    pca <- ade4::dudi.pca(dat, row.w = w, center = TRUE, scale = TRUE, scannf = FALSE, nf = 2)
    scores <- pca$li[, 1:2, drop = FALSE]
    names(scores) <- c("PC1", "PC2")
    set <- rep(1:4, counts)
    global <- scores[set > 2, ]
    density <- function(i) {
      ecospat::ecospat.grid.clim.dyn(glob = global, glob1 = scores[set == i + 2, ],
                                     sp = scores[set == i, ], R = 100)
    }
    zn <- density(1)
    ze <- density(2)
    D <- ecospat::ecospat.niche.overlap(zn, ze, cor = TRUE)$D
    set.seed(12347L + offset)
    eq <- ecospat::ecospat.niche.equivalency.test(
      zn, ze, rep = 1999, intersection = 0, overlap.alternative = "higher", ncores = 1)
    set.seed(12348L + offset)
    sim <- ecospat::ecospat.niche.similarity.test(
      zn, ze, rep = 1999, rand.type = 1, intersection = 0, overlap.alternative = "higher", ncores = 1)
    output <- scores[set <= 2, ]
    output$region <- rep(c("East Asia", "Europe"), counts[1:2])
    save_csv(output, sprintf("output/fit/niche_scores_%d.csv", k))
    variance <- 100 * pca$eig[1:2] / sum(pca$eig)
    stopifnot(length(eq$p.D) == 1, length(sim$p.D) == 1, is.finite(D))
    data.frame(predictors = k, n_native = counts[1], n_europe = counts[2],
               PC1_pct = variance[1], PC2_pct = variance[2], Schoener_D = D,
               equivalency_p = eq$p.D, similarity_p = sim$p.D, randomizations = 1999)
  }
  message("Running PCA-env with seven predictors and ten complete-case predictors.")
  result <- bind_rows(lapply(c(7L, 10L), run))
  save_csv(result, "output/fit/niche.csv")
  ref <- benchmark("niche")
  assert_close(result$PC1_pct, ref$PC1_pct, 1e-5, "PCA axis 1")
  assert_close(result$PC2_pct, ref$PC2_pct, 1e-5, "PCA axis 2")
  if (max(abs(result$Schoener_D - ref$Schoener_D)) > 1e-4) warning("Review PCA-env overlap against results/tables/niche.csv.")
}
