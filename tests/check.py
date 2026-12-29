"""Verify the study archive. Add --maps to read the GeoTIFFs with GDAL."""
from collections import Counter, defaultdict
from csv import DictReader
import gzip
import hashlib
from math import isclose, fsum
from pathlib import Path
import statistics
import sys

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
TABLE = ROOT / "results/tables"


def records(path):
    reader = gzip.open if path.suffix == ".gz" else open
    with reader(path, "rt", encoding="utf-8", newline="") as stream:
        yield from DictReader(stream)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def near(value, expected, message, tol=1e-7):
    require(isclose(value, float(expected), abs_tol=tol, rel_tol=1e-10),
            f"{message}: obtained {value}, expected {expected}")


def check_files():
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        require(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name)
    print("Archive checksums verified.")


def check_samples():
    x = list(records(DATA / "calibration.csv.gz"))
    require(len(x) == len({row["cell_id"] for row in x}) == 22493, "European cells")
    require(Counter(row["source"] for row in x) ==
            {"GBIF": 12489, "Brussa_field": 4, "background": 10000}, "Sample sources")
    ids = list(records(DATA / "europe_records.csv.gz"))
    require([r["cell_id"] for r in ids] == [r["cell_id"] for r in x if r["pa"] == "1"],
            "Presence identifiers")
    require(all(0 <= float(r["snap_distance_m"]) <= 1500 for r in ids), "Assignment distance")
    providers = Counter(r["dataset_key"] for r in ids if r["dataset_key"])
    sources = list(records(DATA / "Supplementary_Data_S1.csv"))
    require(providers == {r["dataset_key"]: int(r["N_representative_GBIF_cells"])
                          for r in sources if r["range_status"] == "invaded"}, "GBIF providers")
    require(sum(int(r["N_representative_GBIF_cells"]) for r in sources if r["range_status"] == "native")
            == 323, "Native provenance")
    count = Counter(r["europe_candidate"] for r in records(DATA / "spatial/screened_ids.csv.gz"))
    require(count["1"] == 169303 and sum(count.values()) == 194378, "Candidate records")
    for f, n in {"asia_records.csv": 323, "europe_records_10.csv.gz": 6158,
                 "asia_background_7.csv.gz": 30000, "asia_background_10.csv.gz": 30000,
                 "europe_background_7.csv.gz": 30000, "europe_background_10.csv.gz": 30000}.items():
        require(sum(1 for _ in records(DATA / "niche" / f)) == n, f)
    flags = list(records(DATA / "diagnostics/coordinate_flags.csv.gz"))
    require(len(flags) == 12489 + 323, "Coordinate diagnostics")
    for row in flags:
        require(int(row["any_flag"]) == max(int(v) for k, v in row.items()
                if k not in ("region", "gbif_id", "any_flag")), "Coordinate flag aggregation")
    print("Samples, background matrices and GBIF provenance verified.")
    cv = list(records(DATA / "diagnostics/validation.csv"))
    require(len(cv) == 75 and sum(bool(r["Boyce"]) for r in cv) == 25, "Fold metrics")
    for r in cv:
        test = [v for v in x if v["fold"] == r["fold"]]
        require(len(test) == int(r["n_test"]) and sum(int(v["pa"]) for v in test)
                == int(r["n_test_presence"]), "Validation sample sizes")
        near(float(r["sensitivity"]) + float(r["specificity"]) - 1, r["tss"], "TSS")
    for row in records(TABLE / "TableS7_buffers.csv"):
        for key in ["auc", "tss", "specificity", "sensitivity"]:
            v = [float(r[key]) for r in cv if (r["buffer_km"], r["algorithm"]) ==
                 (row["buffer_km"], row["algorithm"])]
            require(len(v) == 5, "Fold count")
            near(statistics.mean(v), row[key], "Buffer comparison")
    cut = [float(r["training_threshold"]) for r in cv if r["buffer_km"] == "800"
           and r["algorithm"] != "ENSEMBLE"]
    require(len(cut) == 20, "Training thresholds")
    threshold = statistics.mean(cut)
    near(threshold, 0.371941797704686, "Youden threshold", 1e-12)
    loss = defaultdict(list)
    for r in records(DATA / "diagnostics/permutations.csv"):
        loss[r["algorithm"], r["predictor"]].append(float(r["delta_auc"]))
    for r in records(TABLE / "TableS6_importance.csv"):
        v = loss[r["algorithm"], r["predictor"]]
        require(len(v) == 50, "Permutation repetitions")
        near(statistics.mean(v), r["mean_delta_AUC"], "Importance")
        near(statistics.stdev(v), r["sd_delta_AUC"], "Importance SD")
    print("Buffered validation, training threshold and importance verified.")
    return threshold


def check_support():
    rows = list(records(DATA / "diagnostics/climate_support.csv"))
    require(len(rows) == 147, "Climate diagnostics")
    for ref in records(TABLE / "TableS8C_climate_support.csv"):
        subset = [r for r in rows if (r["SSP"], r["period"]) == (ref["SSP"], ref["period"])]
        n = sum(int(r["n_cells"]) for r in subset)
        require(n == 230964 * (1 if ref["SSP"] == "Current" else 5), "Climate support grid")
        for key in ref:
            if key.startswith("pct_"):
                near(fsum(float(r[key]) * int(r["n_cells"]) for r in subset) / n,
                     ref[key], "Table S8C")
    print("Area-wide climate diagnostics verified for all periods and pathways.")


def check_maps(threshold):
    from osgeo import gdal, ogr, osr
    import numpy as np
    gdal.UseExceptions()
    ds = gdal.Open(str(DATA / "spatial/current.tif"))
    transform = ds.GetGeoTransform()
    raster = ds.ReadAsArray().ravel()
    index = np.flatnonzero(np.isfinite(raster))
    current = raster[index].astype(float)
    require(len(index) == 230964, "Current footprint")
    vector = ogr.Open(str(DATA / "spatial/coastal_belt.gpkg"))
    layer = vector.GetLayerByName("coastal_belt")
    require(layer.GetFeatureCount() == 1, "Coastal belt feature count")
    feature = layer.GetNextFeature()
    geom = feature.GetGeometryRef().Clone()
    require(geom.IsValid() and geom.GetGeometryCount() == 166, "Coastal geometry")
    metric = osr.SpatialReference()
    metric.ImportFromEPSG(3035)
    geom.TransformTo(metric)
    near(geom.GetArea() / 1e6, 59069.9267, "Vector belt area", .02)
    layer.ResetReading()
    mask = gdal.GetDriverByName("MEM").Create("", ds.RasterXSize, ds.RasterYSize, 1, gdal.GDT_Byte)
    mask.SetProjection(ds.GetProjection())
    mask.SetGeoTransform(transform)
    gdal.RasterizeLayer(mask, [1], layer, burn_values=[1], options=["ALL_TOUCHED=TRUE"])
    touched = mask.ReadAsArray().ravel()
    require(touched.sum() == 231908 and touched[index].all(), "Coastal belt intersection")
    print("Vector belt, geographic intersection and climatic footprint verified.")
    near(current.mean(), 0.364247543045317, "European mean")
    cells = np.loadtxt(DATA / "spatial/cells.csv.gz", skiprows=1, delimiter=",")
    require(np.array_equal(cells[:, 0], index + 1), "Cell order")
    latitude = transform[3] + (index // ds.RasterXSize + .5) * transform[5]
    full = cells[:, 2]
    land = cells[:, 1] * full
    near(full.sum(), 114245.336441773, "Full-cell area")
    near(land.sum(), 58904.958817641, "Landward area")
    near(full[current >= threshold].sum(), 52651.6989564901, "Current suitable area")
    near(land[current >= threshold].sum(), 27560.9162454268, "Current landward area")
    ref = {(r["GCM"], r["SSP"], r["Period"]): r for r in records(TABLE / "TableS2AB_projections.csv")}
    groups = defaultdict(list)
    for s in records(DATA / "scenarios.csv"):
        label = {"ssp126": "SSP1-2.6", "ssp585": "SSP5-8.5"}[s["ssp"]]
        expected = ref.pop((s["gcm"], label, s["period"]))
        f = gdal.Open(str(DATA / "projections" / s["file"]))
        require(f.GetGeoTransform() == transform and f.GetProjection() == ds.GetProjection(), s["file"])
        bands = []
        for i in [1, 2]:
            layer = f.GetRasterBand(i).ReadAsArray().ravel()
            require(np.array_equal(np.flatnonzero(np.isfinite(layer)), index), "Future footprint")
            bands.append(layer[index].astype(float))
        future, change = bands
        require(np.max(np.abs(future - current - change)) < 2e-7, "Change consistency")
        near(future.mean(), expected["Future_mean"], "Mean suitability")
        near(change.mean(), expected["Delta_mean"], "Mean change")
        near(full[future >= threshold].sum(), expected["Full_cell_suitable_km2"], "Full area")
        near(land[future >= threshold].sum(), expected["Approx_landward_suitable_km2"], "Land area")
        groups[label, s["period"]].append(change)
    require(not ref and len(groups) == 4, "Scenario combinations")
    for r in records(TABLE / "TableS2C_change.csv"):
        d = np.column_stack(groups[r["SSP"], r["Period"]])
        near(np.average(d.mean(axis=1), weights=full), r["weighted_mean_delta_full_pixel"], "Weighted change")
        near(d.mean(), r["mean_delta"], "Unweighted change")
    late = np.column_stack(groups["SSP5-8.5", "2071-2100"])
    band = np.digitize(latitude, [40, 45, 50, 55, 60, 65])
    for i, r in enumerate(records(TABLE / "TableS8B_latitude.csv")):
        d = late if i == 7 else late[band == i]
        require(len(d) == int(r["n_cells"]), "Latitude count")
        near(d.mean(), r["mean_delta"], "Latitude change")
        for direction, votes in [("increase", d > 0), ("decrease", d < 0)]:
            near(100 * (votes.sum(axis=1) == 5).mean(), r[direction + "_5_pct"], "Unanimity")
            near(100 * (votes.sum(axis=1) >= 4).mean(), r[direction + "_at_least_4_pct"], "Agreement")
    print("Current grid, all 20 projections, latitude summaries and area estimates verified.")


if __name__ == "__main__":
    check_files()
    cut = check_samples()
    check_support()
    if "--maps" in sys.argv:
        check_maps(cut)
