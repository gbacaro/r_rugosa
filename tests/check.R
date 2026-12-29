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
stopifnot(identical(band_id(c(39, 40, 45, 50, 55, 60, 65)), 1:7))
stopifnot(auc(c(0, 0, 1, 1), c(.1, .2, .8, .9)) == 1)
stopifnot(auc(c(0, 1), c(.5, .5)) == .5)
stopifnot(all(europe_folds(a$x, metric_points(a$x)) == a$x$fold))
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
