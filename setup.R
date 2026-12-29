#!/usr/bin/env Rscript
source("R/shared.R")
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "report"
stopifnot(mode %in% c("check", "report", "fit", "project", "sources", "all"))
required <- dependencies(mode)
missing <- setdiff(required, rownames(installed.packages()))
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
check_packages(mode)
