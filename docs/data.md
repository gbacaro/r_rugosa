# Data dictionary

## Observations and calibration

All geographic coordinates are longitude and latitude in decimal degrees, WGS 84. Compressed CSV files use gzip. R can read them directly with `read.csv()`. Identifiers are keys and should be read as text when importing to spreadsheets.

| File under `data/` | Unit and use |
| --- | --- |
| `calibration.csv.gz` | One row per European modelling cell. The 12,493 presences precede the 10,000 background cells in model-fitting order. The `pa` field codes presence as 1 and background as 0. A background cell has no confirmed absence status. |
| `europe_records.csv.gz` | Representative source ID, country, assignment method, distance in metres and GBIF dataset identifier for each presence. Strip the `GBIF_` prefix to join the archived download. Brussa observations have field IDs and no GBIF dataset key. |
| `brussa.csv` | Seven field observations in four coastal cells. IDs link the field observations to the representatives. |
| `spatial/screened_ids.csv.gz` | GBIF identifiers after record screening and coordinate deduplication. The European candidate flag identifies the subset selected by geography before coastal assignment. |
| `Supplementary_Data_S1.csv` | Counts by range, dataset and publishing organization. Percentages use 12,489 European or 323 East Asian GBIF representatives as denominators. |
| `diagnostics/coordinate_flags.csv.gz` | CoordinateCleaner diagnostics by GBIF ID. A value of 1 denotes a flag. The indicators can overlap. Country centroids, capitals, institutions and sea flags are diagnostics and were not applied as automatic exclusions. |
| `predictors.csv` | Predictor names and membership of the two niche analyses and distribution models. |

The primary calibration table contains isothermality (`bio3`), mean wettest- and driest-quarter temperatures (`bio8`, `bio9`), precipitation seasonality (`bio15`), warmest-quarter precipitation (`bio18`), growing season length (`gsl`) and growing season temperature (`gst`). The ten-variable comparison also includes `bio10`, `bio19` and frost change frequency (`fcf`). Values retain the numerical scales used for fitting.

## Climatic niche samples

The files under `data/niche/` contain the predictor matrices used in the two PCA-env analyses. The matrices preserve the original row order. For export to CSV, the stored centred and scaled PCA inputs were transformed back to the climatic scale with the fitted centre and norm. The common predictors were checked against the European calibration data.

* `asia_records.csv` contains 323 native records with GBIF IDs, coordinates and all ten variables.
* The European seven-variable sample comprises the presence rows of `calibration.csv.gz`. The 6,158 complete cases in `europe_records_10.csv.gz` are linked by `cell_id`.
* Each of the four background files contains 30,000 observations for its range and predictor set. The seven-variable East Asian background includes coordinates for the native transfer experiment. The other background files contain the climatic variables needed for PCA.
* The two background samples for a range are independent draws from different sets of eligible cells. Their row numbers are not join keys.

## Maps and cell areas

The [current map](../data/spatial/current.tif) and [20 future maps](../data/projections) are single-precision GeoTIFFs in EPSG:4326. Cells outside the common coastal grid are NoData. Each map has 7,201 columns and 4,350 rows. The spatial key `cell_id` is the one-based raster index starting at the upper left and increasing across each row. Use the actual raster transform to obtain cell centres.

The [landward 1-km coastal belt](../data/spatial/coastal_belt.gpkg) is a multipart polygon in EPSG:4326. Its area of 59,069.93 km² was calculated in EPSG:3035. Of the 231,908 grid cells intersecting this polygon, 230,964 have complete climatic coverage. Some cell centres lie offshore.

`spatial/cells.csv.gz` gives the area of each complete cell in square kilometres and its approximate fraction within the belt. Multiplication gives the estimated landward area. The sum of full cell areas is 114,245.34 km² and the sum of fractional areas is 58,904.96 km².

`spatial/transfer.csv.gz` links native-trained suitability and the indicator of conditions outside the native calibration range to the same grid. The [scenario index](../data/scenarios.csv) gives file names and climate models. `ssp126` and `ssp585` denote SSP1-2.6 and SSP5-8.5. Periods are 2041–2070 and 2071–2100.

## Diagnostic files

The files in `data/diagnostics/` provide the intermediate results needed to run the report offline. They include fold metrics, training sample sizes, changes in held-out AUC after permutation, partial dependence, native validation, PCA scores, calibration ranges, inter-algorithm dispersion and climate diagnostics. Empty Boyce entries correspond to distances for which the index was not estimated. The current surface has no between-model directional consensus.

Tables S2A and S2B share a file with one row per projection. Table S2C gives the unweighted and full-cell area-weighted means. Table S3 combines performance and sample sizes by fold. Table S4 contains the two spatial definitions of suitable area. Table S8 is split into three CSVs for geographic representation, latitude and climatic support.
