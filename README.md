# Current and future climatic suitability of *Rosa rugosa* along European coasts

Giovanni Bacaro, Sara Ribotta, Yasutaka Nakata, Miris Castello, Valentina Olmo, Gaia Foltran and Daniele Da Re

This repository connects coastal occurrence records, climatic niche comparisons and projections of climatic suitability for *Rosa rugosa*. The European model covers **230,964 coastal cells**. It combines four algorithms and projects suitability under two emissions pathways, two future periods and five global climate models.

[Study data](docs/data.md) · [Analysis methods](docs/methods.md) · [Tables](results/tables) · [Figures](results/figures) · [Maps for GIS](data/projections)

![Mean change in coastal climatic suitability under two pathways and two periods](results/figures/Figure4.png)

*Figure 4. Mean change in suitability across five climate models relative to 1981–2010. The sign of change varies along European coasts. Climatic suitability alone cannot determine local establishment or persistence.*

## Getting started

Download the [repository as a ZIP](https://github.com/gbacaro/r_rugosa/archive/refs/heads/main.zip) and extract it, or clone it with Git.

```sh
git clone https://github.com/gbacaro/r_rugosa.git
cd r_rugosa
```

Open the extracted directory in a terminal. To reproduce the summary tables and figures from the supplied data, run these commands from the repository root.

```sh
Rscript setup.R report
Rscript run.R report
```

The first command installs missing packages from CRAN. The second runs offline. It recomputes 15 tabular summaries and 11 figures in `output/`. The study tables, maps and original figure panels remain unchanged. Figure typography, map outlines and image dimensions may vary across installations. In RStudio, open the repository as a project and run `source("setup.R")` followed by `source("run.R")` in a fresh session.

To inspect the inputs without R, open the CSV tables directly or load the [1-km coastal belt](data/spatial/coastal_belt.gpkg), [current suitability](data/spatial/current.tif) and any [scenario GeoTIFF](data/projections) in QGIS. Band 1 contains suitability. Band 2 of each future raster contains change from the baseline.

## Running the analysis

Each command uses the same study samples. Install the packages for a command with the corresponding argument to `setup.R`. Use `Rscript setup.R all` for the complete package set.

| Command | What it does | Additional inputs |
| --- | --- | --- |
| `Rscript run.R check` | Checks the grid, sample sizes and numerical summaries | None |
| `Rscript run.R report` | Runs the checks and draws all figure panels | None |
| `Rscript run.R fit` | Runs both PCA-env analyses, fits the European and East Asian models, and computes spatial validation, permutation importance and response curves | None |
| `Rscript run.R project` | Projects the fitted models, estimates climatic extrapolation and compares predictions with the archived maps | Fitted models from `fit` and CHELSA layers |
| `Rscript run.R sources` | Checks GBIF provenance and coordinate diagnostics, rebuilds the coastal belt, assigns records to the fixed grid and verifies the background sample | Archived GBIF download and Natural Earth |
| `Rscript run.R all` | Runs source checks, model fitting and projection, then builds tables and plots from the new predictions | Same external sources as `sources` and `project` |

The study used R 4.5.2. The full analysis involves 1,999 randomizations per niche test, spatial cross-validation and 20 projections. Allow time for these steps and disk space for the climate cache. [Methods and dependencies](docs/methods.md) describes the input files, seeds and model settings. Neither a GBIF account nor a new occurrence query is needed.

## Finding a result

| Scientific question | Evidence |
| --- | --- |
| Which coastal occurrences and providers contributed? | [Table 1](results/tables/Table1_observations.csv), [Table S8A](results/tables/TableS8A_geography.csv), [Table S9](results/tables/TableS9_providers.csv) and [Data S1](data/Supplementary_Data_S1.csv) |
| How much climatic niche overlap was observed? | [Niche statistics](results/tables/niche.csv) and [Figure 2](results/figures/Figure2.png) |
| How does performance change with geographic separation? | [Table 2](results/tables/Table2_validation.csv), [Table S3](results/tables/TableS3_validation_folds.csv) and [Table S7](results/tables/TableS7_buffers.csv) |
| What changes across pathways, periods and regions? | [Table 3](results/tables/Table3_suitability.csv), [Table S2](results/tables/TableS2AB_projections.csv), [Table S4](results/tables/TableS4_area.csv) and [Table S8B](results/tables/TableS8B_latitude.csv) |
| How far do projected climates extend beyond the calibration conditions? | [Table S8C](results/tables/TableS8C_climate_support.csv) and [diagnostics by latitude](data/diagnostics/climate_support.csv) |

## Checking the archive

```sh
python3 tests/check.py
```

This check uses the Python standard library. With NumPy and GDAL installed, `python3 tests/check.py --maps` also verifies the coastal polygon, each raster, the latitude summaries and area calculations. The [checksums](SHA256SUMS) cover all data and reference results.

With the report packages and `sf` installed, `Rscript tests/check.R` independently checks the PCA axes, spatial fold assignments and GLM performance across all 15 combinations of fold and exclusion distance.

## Citation and source terms

Cite the authors and study title above, the repository URL and the Git commit used in your analysis. Cite the [GBIF download](https://doi.org/10.15468/dl.4sk5c7), [Brussa field observations](https://doi.org/10.3390/d13120645), [CHELSA](https://doi.org/10.16904/envidat.228) and [Natural Earth](https://www.naturalearthdata.com/) when using those sources. The repository retains its [CC0 dedication](LICENSE). Third-party data retain their respective attribution and reuse terms. Provider identifiers and links are included in [Supplementary Data S1](data/Supplementary_Data_S1.csv).
