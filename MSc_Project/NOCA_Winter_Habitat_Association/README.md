# Urban-NOCA-MTL
Repository for data cleaning, analyses and figure production for MSc project on movements of northern cardinals across urban green spaces in winter.

## Optional faster covariate extraction

[04_Covariates_Extraction_Fast.R](06_scripts/04_Covariates_Extraction_Fast.R) is a separate alternative based on script 04 from `AnneMarie-C/Urban_NOCA`, branch `fix-noca-627-only` (blob `380b078d1dcf04d9273ace9b17938087bee85677`). Existing scripts are unchanged by this alternative. Keep [04_Covariates_Extraction_Helpers.R](06_scripts/04_Covariates_Extraction_Helpers.R) beside it; the alternative sources that helper automatically.

Open the habitat RStudio project, start a fresh R session without restoring `.RData`, and run:

```r
# Only needed if your own key is not already configured for cancensus:
Sys.setenv(CANCENSUS_API_KEY = "your own key")
source("06_scripts/04_Covariates_Extraction_Fast.R")
```

This runs the covariate-table workflow (original sections 1–15). It needs `cancensus`, `sf`, `terra`, `raster`, `sp`, `purrr`, `dplyr` and `tidyr`; three cleaned tracking CSVs; three random-point CSVs; canopy TIFFs; streets; and feeders. It does not regenerate random points. The optional population-density exploration in section 16 stays in the original script. Console checkpoints report time since the previous stage, helping identify the slow stage on the operator's machine.

The alternative accelerates the whole table-generation workflow:

- **Canopy:** the merged rectangular grid contains roughly 292 million cells, including the gap between sites. Write it to a temporary tiled, compressed Float32 GeoTIFF (matching the original merge's default disk precision), then read small local crops. Keep the original grid, merge/resampling method, EPSG:2950 restoration, buffer-cell selection, and missing-value handling. Extract each buffer once for both mean and SD.
- **Canopy cache:** save both statistics by exact projected coordinates and radius, across seasons and observed/available tables. Read ID, Site and Date afresh. New coordinates require new extraction. TIFF checksums, raster geometry/CRS/data type, package versions and spatial-library versions invalidate the cache. Remove the cache after editing extraction rules in the helper.
- **Census:** cache the seven finished census rasters, preserving the original individual queries, fields and 1000 × 1000 grid. Omit the unused broad census query. Delete `cache/census-*.rds` to explicitly refresh the CA21 download; package/settings changes also invalidate the cache.
- **Population and housing:** extract each raster buffer once for both statistics and transform points once per raster, using the original `sp` transformation. Reuse results across the mean/SD calls.
- **Roads:** cast road polygons to boundary lines once. Use spatial indexing to select nearby features before exact intersections. Preserve the original boundary-length calculation, buffer shapes and summed lengths; these remain polygon-boundary lengths, not road centreline lengths. Intersection errors stop the alternative instead of silently becoming zero.
- **Feeders:** find the nearest feature and calculate that distance in EPSG:32618 instead of materializing the full point-by-feeder distance matrix.

The six completed tables have their original filenames under `03_processed_data/fast_covariates/`; caches are under `fast_covariates/cache/`. Existing processed tables remain available for comparison, and script 05 still reads the original directory. The alternative retains the original random-coordinate swap and input-selection rules from the linked branch. Update the alternative too if those rules change later in the original script.

### Local checks and limitations

A fresh-session canopy comparison used 48 observed/available points (eight of each per site), all four radii and both statistics. All 384 values matched the original exactly. With the disk-backed merged raster, extraction took 10.55 s with the original calls, 4.69 s with an empty helper cache, and 0.26 s using the populated in-session cache. The shared disk-backed merge took 6.50 s. These values also matched the previous original-merge reference; reloading the canopy cache was checked.

A road comparison used the full 246,052-feature road layer, one observed point per site and four radii. All 12 lengths matched exactly; original intersections took 11.49 s and indexed intersections took 1.62 s. Feeder distances matched the original full-matrix calculation at those three points. Population/housing means, SDs, missing values and column order matched original extraction on three synthetic census grids; this also exercised the original interleaved observed/random mean/SD call order.

These are component checks, not a whole-workflow timing or validation of all newly corrected data. Live census downloading and a complete six-table regeneration were not run because `cancensus` is unavailable in this local R installation. Both new scripts passed R parsing. Compare the separate tables before using them in the manuscript models.
