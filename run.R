#!/usr/bin/env Rscript
# All commands run from the repository root.
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "report"
modes <- c("check", "report", "fit", "project", "sources", "all")
if (length(args) > 1 || !mode %in% modes) {
  stop("Choose one command: ", paste(modes, collapse = ", "))
}
if (!file.exists("data/scenarios.csv")) stop("Run Rscript run.R from the repository root.")
source("R/shared.R")
source("R/tables.R")
source("R/figures.R")
source("R/niche.R")
source("R/models.R")
source("R/projections.R")
source("R/sources.R")

options(stringsAsFactors = FALSE, timeout = max(600L, getOption("timeout")))
set.seed(12345)
check_packages(mode)
dir.create("output", showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), "output/session.txt")
a <- load_study()
validate_study(a)

if (mode %in% c("sources", "all")) audit_sources(a)
if (mode %in% c("fit", "all")) {
  fit_niche(a)
  fit_models(a)
}
if (mode %in% c("project", "all")) {
  project_models(a)
}
if (mode %in% c("check", "report", "all")) {
  if (mode == "all") a <- use_fitted_results(a)
  derived <- summarize_study(a)
  if (mode != "all") verify_results(derived)
  if (mode != "check") {
    save_tables(derived, "output/tables")
    draw_figures(a, derived)
    if (mode == "all") {
      save_csv(a$niche, "output/tables/niche.csv")
      comparison <- derived$tables$Table3_suitability
      comparison$reference <- benchmark("Table3_suitability")$Mean_suitability
      comparison$difference <- comparison$Mean_suitability - comparison$reference
      save_csv(comparison, "output/comparison.csv")
    }
  }
}
writeLines(capture.output(sessionInfo()), "output/session.txt")
message("Completed: ", mode, ". See output/ for generated files.")
