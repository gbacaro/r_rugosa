#!/usr/bin/env Rscript
source("R/shared.R")
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "report"
stopifnot(mode %in% c("check", "report", "fit", "project", "sources", "all"))
required <- dependencies(mode)
missing <- setdiff(required, rownames(installed.packages()))
if (length(missing)) {
  if (file.access(.libPaths()[1], 2L) != 0L) {
    user_lib <- path.expand(strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep, fixed = TRUE)[[1]][1])
    if (is.na(user_lib) || !nzchar(user_lib)) stop("Set R_LIBS_USER to a writable R package directory.")
    dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
    if (file.access(user_lib, 2L) != 0L) stop("Cannot write to the R user library.")
    .libPaths(c(user_lib, .libPaths()))
  }
  options(timeout = max(600L, getOption("timeout")))
  install.packages(missing, repos = "https://cloud.r-project.org")
}
check_packages(mode)
