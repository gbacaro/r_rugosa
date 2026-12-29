# Analysis guide

[Study overview](../README.md) · [Data dictionary](data.md)

## Software and execution

The study ran in R 4.5.2 with ecospat 4.1.3, terra 1.8-86 and sf 1.0-23. Package and geospatial library versions can affect spatial operations, fitted values and randomization tests. Each run records the session in `output/session.txt`. The setup script installs missing dependencies from CRAN and leaves installed packages in place.

| Step | R packages or system requirements |
| --- | --- |
| Check | terra |
| Report | terra, ggplot2, maps, MASS and scales |
| Model fitting and projection | terra, sf, mgcv, ranger, maxnet, ade4 and ecospat |
| Source verification | terra, sf, rnaturalearth, rnaturalearthdata, jsonlite, data.table and CoordinateCleaner |

Linux installations from source need a compiler toolchain and the GDAL, PROJ, GEOS and udunits2 development libraries. Use a fresh R session and run all commands at the repository root. Downloaded data go under `cache/`. Repeated commands replace their own generated files under `output/`. The project has no dependency on a saved R workspace.

## Occurrence records

[Source code](../R/sources.R) · [GBIF archive](https://doi.org/10.15468/dl.4sk5c7) · [Brussa observations](https://doi.org/10.3390/d13120645)

The source check retrieves the original GBIF download through its DOI. If the archive is already available, save it as `cache/gbif.zip`. Only the occurrence table is read. The check compares eligible IDs with the archived selection and uses that selection to reconstruct the European sample. The 323 native records are supplied as a geographically defined sample. Their GBIF identifiers are used to verify provider attribution.

Eligible records have valid geographic coordinates, one of three observation bases (human observation, observation or preserved specimen) and reported uncertainty no greater than 5,000 m when available. Duplicate coordinates were grouped at five decimal places, with preference for lower reported uncertainty followed by record ID.

CoordinateCleaner flags were retained as diagnostics. They did not determine record exclusion. Among the 12,489 European GBIF representatives, 4,299 had at least one flag. The sea test flagged 4,105 and the tests for capitals, country centroids or institutions flagged 285 distinct records. These categories overlap. In East Asia, 98 of 323 records had a sea flag. A flag alone does not establish that a record is erroneous.

The report writes the counts by region to `output/coordinate_flag_counts.csv`. The source check reruns the tests on the original coordinates of the selected GBIF records, checks that all expected indicators are present and writes a record-level comparison to `output/sources/coordinate_flags.csv`. Differences in package versions or reference maps may affect flags. The comparison preserves the study sample.

The European belt intersects a 1,000 m buffer around medium-scale [Natural Earth](https://www.naturalearthdata.com/) coastlines with European land in EPSG:3035. The geographic window spans 15° W to 45° E and 30° N to 72° N. It includes European Thrace. Country selection accounts for Natural Earth codes for France and Norway. Cells touching the belt qualify if climate data are complete across the seven model predictors in all periods and scenarios.

Each observation is assigned to its eligible cell or to the nearest eligible cell centre within 1,500 m. Records sharing a cell are ranked by source (GBIF first), distance and ID. From the remaining grid, 10,000 background cells were drawn without replacement more than 1,000 m from any presence-cell centre, using seed 12345. Both the cell assignment and the background draw are checked.

## Climatic niche and model fitting

[Niche analysis](../R/niche.R) · [Species distribution models](../R/models.R)

The two PCA-env analyses use the supplied range-specific samples. The original background draws used seeds 12345 and 12346 for East Asia and Europe, with 10 added for the ten-predictor analysis. Centring, scaling and axis estimation use equal weights for all 60,000 background cells and zero weights for occurrences. The first two axes define a 100 × 100 grid. Schoener’s D is corrected for climatic availability. Equivalency and similarity tests each use 1,999 randomizations, a higher-overlap alternative and intersection 0. Similarity uses randomization type 1.

The model ensemble averages the predicted responses of a binomial GLM, binomial GAM with basis dimension 4, a 500-tree probability forest and Maxnet with linear and quadratic features and cloglog output. Predictors are standardized on the training rows of each fit. Forests use one thread and seed 12345 plus the fold number for validation, or 12345 for the full fit.

European validation orders the centres of 200-km blocks along a 70° axis and balances five folds by presence count. The same test folds are used for exclusions of 0, 400 and 800 km around held-out presences. The threshold is the mean of the 20 algorithm-by-fold training thresholds at 800 km. Each is selected by maximizing Youden’s index over 501 training quantiles. The ensemble threshold is excluded from that mean.

Each held-out predictor is permuted ten times per fold at 800 km. Partial dependence for the four leading ensemble predictors uses 40 values over the observed range and 3,000 sampled calibration rows. The independent native model uses 10,000 background cells sampled from the 30,000 native PCA background cells and five folds of 150-km blocks.

## Climate layers and projections

[Projection code](../R/projections.R) · [CHELSA climatologies](https://www.chelsa-climate.org/datasets/chelsa_climatologies) · [Scenario file list](../data/scenarios.csv)

The supplied projection GeoTIFFs are model outputs. Reprojecting freshly fitted models requires CHELSA 2.1 climatic predictors. The `project` command reads geographic windows through GDAL and caches them under `cache/chelsa/`. It requires an HTTPS-enabled GDAL installation with range requests. The same directory accepts the original CHELSA GeoTIFFs with their provider filenames. To list the source URLs from the repository root, run the following in R.

```r
source("R/shared.R")
source("R/projections.R")
scenarios <- read_data("scenarios.csv")
vapply(variables, function(v) climate_urls(v)[1], character(1))
unlist(lapply(seq_len(nrow(scenarios)), function(i) {
  vapply(predictors, function(v) climate_urls(v, scenarios[i, ])[1], character(1))
}))
```

The projection stage verifies current predictor values against calibration and background samples. It writes one current map, 20 two-band projection maps, climatic support diagnostics, inter-algorithm uncertainty and a comparison with the archived outputs. It checks climatic completeness for the reconstructed coastal belt when available and uses the supplied GeoPackage otherwise.

## Reading the summaries

[Table calculations](../R/tables.R) · [Figure code](../R/figures.R)

For each future cell, the number of models projecting a decrease is subtracted from the number projecting an increase. A score of +5 or −5 indicates unanimous agreement on direction. The stored change band preserves the sign before the suitability rasters were rounded to single precision. Figure S6 applies the threshold to the five-model mean, while the area tables apply it to individual projections.

Climatic extrapolation is evaluated against the calibration and presence-only predictor ranges and the 99th percentile of squared Mahalanobis distances in calibration space. Table S8C weights band percentages by the number of cells and averages the five models within a pathway and period. These are descriptive indicators of climatic support. Regional projections need field evidence to assess local invasion risk.

The report command reconstructs the summaries from stored numerical inputs, including fold metrics, permutation results and climate diagnostics. The fit command recomputes niche tests and models. The all command passes newly fitted results into the reporting functions. Compare `output/comparison.csv` and `output/projections/comparison.csv` with the study estimates when changing the R or data environment.
