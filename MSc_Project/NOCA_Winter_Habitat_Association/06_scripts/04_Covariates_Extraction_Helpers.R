# Helpers for 04_Covariates_Extraction_Fast.R.
# Keep raster::extract's buffer-cell selection and na.rm = TRUE semantics.
# Cache both statistics together, by exact projected coordinates and radius.
# Metadata such as Site, ID and Date is deliberately never cached.

canopy_extract_fast <- local({
  cache <- NULL
  cache_file <- NULL

  function(x, y, buffer, fun) {
    if (length(fun) != 1L || !fun %in% c("mean", "sd")) {
      stop("The fast canopy helper supports only mean and sd.")
    }
    if (length(buffer) != 1L || !is.finite(buffer) || buffer <= 0) {
      stop("Supply one positive buffer radius in metres.")
    }
    if (raster::isLonLat(x)) {
      stop("The canopy raster must use a projected CRS in metres.")
    }

    if (is.null(cache)) {
      source_files <- c(
        "01_downloaded_data/raster_canopee_2950_zone1.tif",
        "01_downloaded_data/raster_canopee_2950_zone2.tif"
      )
      if (!all(file.exists(source_files))) {
        stop("Run from the habitat RStudio project directory; canopy TIFFs are missing.")
      }
      cache_dir <- getOption(
        "noca.canopy_cache_dir", "03_processed_data/fast_covariates/cache"
      )
      dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
      cache_file <<- file.path(cache_dir, "canopy_statistics.rds")
      signature <- list(
        version = 3L,
        source_md5 = tools::md5sum(source_files),
        extent = as.vector(raster::extent(x)),
        resolution = raster::res(x),
        dimensions = dim(x),
        data_type = raster::dataType(x),
        crs = raster::projection(x),
        packages = vapply(c("raster", "terra", "sf", "sp"), function(p) {
          as.character(utils::packageVersion(p))
        }, character(1)),
        spatial_libraries = sf::sf_extSoftVersion()
      )
      previous <- if (file.exists(cache_file)) readRDS(cache_file) else NULL
      if (!is.null(previous) && identical(previous$signature, signature)) {
        cache <<- previous
      } else {
        message("Starting a new canopy cache (new inputs, settings or software).")
        cache <<- list(signature = signature, values = data.frame(
          key = character(), mean = numeric(), sd = numeric()
        ))
      }
    }

    points <- sf::st_transform(y, sf::st_crs(raster::crs(x)))
    xy <- sf::st_coordinates(points)
    if (nrow(xy) != nrow(points) || ncol(xy) != 2L || any(!is.finite(xy))) {
      stop("Expected finite, two-dimensional POINT geometries.")
    }
    keys <- paste(sprintf("%.17g", xy[, 1]), sprintf("%.17g", xy[, 2]), buffer)
    missing <- which(!duplicated(keys) & !keys %in% cache$values$key)
    message(sprintf("Canopy %s, %s m: %d cached; %d new locations.",
                    fun, buffer, length(keys) - length(missing), length(missing)))

    # Group nearby points before cropping. A batch spanning MBO and CON would
    # otherwise load a large rectangle of unused cells between the study sites.
    tiles <- paste(floor(xy[missing, 1] / 1000), floor(xy[missing, 2] / 1000))
    chunks <- unlist(lapply(split(missing, tiles), function(indices) {
      split(indices, ceiling(seq_along(indices) / 16L))
    }), recursive = FALSE)
    for (indices in chunks) {
      point_chunk <- points[indices, , drop = FALSE]
      chunk_xy <- xy[indices, , drop = FALSE]
      pad <- buffer + 2 * max(raster::res(x))
      bbox <- raster::extent(
        min(chunk_xy[, 1]) - pad, max(chunk_xy[, 1]) + pad,
        min(chunk_xy[, 2]) - pad, max(chunk_xy[, 2]) + pad
      )
      overlap <- raster::intersect(raster::extent(x), bbox)
      if (is.null(overlap)) {
        cells <- rep(list(NA_real_), length(indices))
      } else {
        # Cropping keeps the merged raster's existing pixel grid and CRS.
        # No resampling, interpolation, terra replacement or new buffer geometry.
        small_raster <- raster::crop(x, overlap, snap = "out")
        cells <- raster::extract(small_raster, point_chunk, buffer = buffer)
      }
      result <- data.frame(
        key = keys[indices],
        mean = vapply(cells, function(v) {
          v <- stats::na.omit(v)
          if (length(v)) mean(v) else NA_real_
        }, numeric(1)),
        sd = vapply(cells, function(v) stats::sd(v, na.rm = TRUE), numeric(1))
      )
      cache$values <<- rbind(cache$values, result)
      # Save each batch, so completed locations survive an interrupted run.
      temporary <- tempfile("canopy-", tmpdir = dirname(cache_file))
      saveRDS(cache, temporary)
      if (!file.copy(temporary, cache_file, overwrite = TRUE)) {
        stop("Could not save the canopy cache.")
      }
      unlink(temporary)
    }
    cache$values[[fun]][match(keys, cache$values$key)]
  }
})

# Keep the original census query, grid and rasterization, but save the finished
# raster so later runs do not repeat the download and rasterization.
noca_census_raster <- function(vector_code, field_name) {
  cache_dir <- "03_processed_data/fast_covariates/cache"
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  cache_file <- file.path(cache_dir, paste0("census-", vector_code, ".rds"))
  signature <- list(
    version = 1L, dataset = "CA21", region = "24462", level = "DA",
    vector = vector_code, field = field_name,
    extent = c(-74.2, -73.5, 45.4, 45.8), dimensions = c(1000L, 1000L),
    packages = vapply(c("cancensus", "raster", "sf", "sp"), function(p) {
      as.character(utils::packageVersion(p))
    }, character(1)),
    spatial_libraries = sf::sf_extSoftVersion()
  )
  if (file.exists(cache_file)) {
    previous <- readRDS(cache_file)
    if (identical(previous$signature, signature)) {
      message("Using cached census raster: ", vector_code)
      return(previous$raster)
    }
  }
  message("Downloading and rasterizing census vector: ", vector_code)
  data <- cancensus::get_census(
    dataset = "CA21", regions = list(CMA = "24462"),
    vectors = c(vector_code), level = "DA", geo_format = "sf"
  )
  template <- raster::raster(
    ncol = 1000, nrow = 1000,
    ext = raster::extent(c(-74.2, -73.5, 45.4, 45.8))
  )
  result <- raster::rasterize(as(data, "Spatial"), template, field = field_name)
  # Each census grid is only one million cells; embed its values in the RDS
  # rather than retaining a reference to a temporary raster file.
  result <- raster::readAll(result)
  saveRDS(list(signature = signature, raster = result), cache_file)
  result
}

# Compute both population/housing statistics in one extraction. The immediately
# following SD call reuses the values. Preserve the original column ordering.
noca_population_extract <- local({
  previous <- list()
  function(df, sf_object, rasters, buffers, stat) {
    if (!stat %in% c("mean", "sd")) stop("Expected mean or sd.")
    signature <- list(points = sf::st_geometry(sf_object), buffers = buffers,
                      rasters = rasters)
    index <- which(vapply(previous, function(x) identical(x$signature, signature), logical(1)))
    if (!length(index)) {
      values <- list()
      for (raster_name in names(rasters)) {
        layer <- rasters[[raster_name]]
        # This is the same sp transformation raster::extract() uses internally,
        # performed once per layer rather than once per radius/statistic.
        points <- as(sf_object, "Spatial")
        if (!raster::compareCRS(points, layer)) {
          points <- sp::spTransform(points, raster::crs(layer))
        }
        for (radius in buffers) {
          cells <- raster::extract(layer, points, buffer = radius)
          for (measure in c("mean", "sd")) {
            name <- paste0(measure, "_", raster_name, "_", radius, "_m")
            f <- match.fun(measure)
            values[[name]] <- vapply(cells, function(v) {
              v <- stats::na.omit(v)
              if (length(v)) f(v) else NA_real_
            }, numeric(1))
          }
        }
      }
      index <- length(previous) + 1L
      previous[[index]] <<- list(signature = signature, values = values)
    }
    for (raster_name in names(rasters)) {
      for (radius in buffers) {
        name <- paste0(stat, "_", raster_name, "_", radius, "_m")
        df[[name]] <- previous[[index]]$values[[name]]
      }
    }
    df
  }
})

# Preserve lengths of polygon boundaries (the original MULTILINESTRING cast).
# Spatial indexing removes distant roads before expensive exact intersections.
noca_road_lengths <- function(points, roads_lines, buffers) {
  points <- sf::st_geometry(points)
  roads_lines <- sf::st_geometry(roads_lines)
  nearby <- lengths(sf::st_intersects(
    roads_lines, sf::st_buffer(points, dist = max(buffers))
  )) > 0L
  roads_lines <- roads_lines[nearby]
  result <- data.frame(row.names = seq_along(points))
  for (radius in buffers) {
    message("Road lengths: ", length(points), " points, ", radius, " m")
    point_buffers <- sf::st_buffer(points, dist = radius)
    candidates <- sf::st_intersects(point_buffers, roads_lines)
    result[[paste0("Road_Length_", radius, "_m")]] <- vapply(
      seq_along(points), function(i) {
        if (!length(candidates[[i]])) return(0)
        clipped <- sf::st_intersection(point_buffers[i], roads_lines[candidates[[i]]])
        sum(as.numeric(sf::st_length(clipped)))
      }, numeric(1)
    )
  }
  result
}

# Projected nearest-neighbour lookup replaces the full point-by-feeder matrix.
noca_nearest_feeder <- function(points, feeders) {
  if (!nrow(feeders)) stop("The feeder table is empty.")
  nearest <- sf::st_nearest_feature(points, feeders)
  as.numeric(sf::st_distance(points, feeders[nearest, ], by_element = TRUE))
}
