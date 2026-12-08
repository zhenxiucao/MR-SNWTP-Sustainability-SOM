# 1-km annual SOM and K-means classification
# Input variables: ERI, grain production (GP), and GDP response coefficients
# Study years: 2010, 2015, 2020
# SOM: 8 x 8 hexagonal grid; K-means: K = 6

required_packages <- c("terra", "kohonen", "cluster")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install required R packages: ", paste(missing_packages, collapse = ", "))
}
suppressPackageStartupMessages({
  library(terra)
  library(kohonen)
  library(cluster)
})

# User configuration
# Run this script with the working directory set to this folder.
# Place the nine input GeoTIFFs in data/input/ or change input_dir below.
input_dir <- file.path("data", "input")
output_dir <- "SOM_outputs_1km"
years <- c(2010L, 2015L, 2020L)

random_seed <- 2020L
max_training_pixels <- 50000L
som_grid_x <- 8L
som_grid_y <- 8L
som_grid_topology <- "hexagonal"
som_training_length <- 200L
som_learning_rate <- c(0.05, 0.01)
selected_k <- 6L
candidate_k <- 2:10
original_kmeans_nstart <- 30L
validation_kmeans_nstart <- 100L
kmeans_stability_repeats <- 20L

# The nine source coefficient rasters are expected to be 1-km projected grids.
# The script audits each source raster BEFORE any alignment/resampling.
expected_resolution_m <- 1000
resolution_tolerance_m <- 1

if (!selected_k %in% candidate_k) stop("selected_k must occur in candidate_k")
if (!length(years)) stop("No years specified")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

input_paths <- function(year) {
  suffix <- sprintf("%02d", year %% 100L)
  c(
    b_ERI = file.path(input_dir, paste0("wyeri", suffix, ".tif")),
    b_GP = file.path(input_dir, paste0("wyls", suffix, ".tif")),
    b_GDP = file.path(input_dir, paste0("wygdp", suffix, ".tif"))
  )
}

audit_source_raster <- function(r, path, year, feature) {
  resolution <- terra::res(r)
  crs_text <- terra::crs(r, proj = TRUE)
  projected <- !isTRUE(terra::is.lonlat(r)) &&
    !is.na(crs_text) && nzchar(crs_text)
  metre_units <- !is.na(crs_text) &&
    grepl("units=m|metre|meter", crs_text, ignore.case = TRUE)
  e <- terra::ext(r)

  resolution_ok <- isTRUE(
    projected && metre_units &&
      all(abs(resolution - expected_resolution_m) <= resolution_tolerance_m)
  )

  failure_reason <- if (!projected) {
    "Geographic CRS; projected metre grid required"
  } else if (!metre_units) {
    "Could not verify metre-based CRS units"
  } else if (!resolution_ok) {
    "Native resolution is not approximately 1000 m"
  } else {
    "PASS"
  }

  data.frame(
    year = year,
    feature = feature,
    filename = basename(path),
    resolution_x = resolution[1L],
    resolution_y = resolution[2L],
    ncol = ncol(r),
    nrow = nrow(r),
    xmin = e[1L], xmax = e[2L], ymin = e[3L], ymax = e[4L],
    n_cells = terra::ncell(r),
    projected = projected,
    metre_units_verified = metre_units,
    resolution_check = if (resolution_ok) "PASS" else "FAIL",
    failure_reason = failure_reason,
    crs = crs_text,
    stringsAsFactors = FALSE
  )
}

audit_all_source_rasters <- function() {
  audit_rows <- list()
  missing_files <- character(0)
  idx <- 1L

  for (yr in years) {
    paths <- input_paths(yr)
    for (i in seq_along(paths)) {
      if (!file.exists(paths[i])) {
        missing_files <- c(missing_files, paths[i])
        next
      }
      r <- terra::rast(paths[i])
      if (terra::nlyr(r) != 1L) {
        stop("Each source coefficient raster must have one layer: ", paths[i])
      }
      audit_rows[[idx]] <- audit_source_raster(
        r, paths[i], yr, names(paths)[i]
      )
      idx <- idx + 1L
    }
  }

  if (length(missing_files)) {
    stop("Missing source coefficient raster(s): ",
         paste(missing_files, collapse = "; "))
  }

  audit <- do.call(rbind, audit_rows)
  write.csv(audit,
            file.path(output_dir, "Input_Raster_Audit_All_Years.csv"),
            row.names = FALSE)

  failed <- audit[audit$resolution_check != "PASS", , drop = FALSE]
  if (nrow(failed)) {
    details <- paste(
      sprintf("%s / %s / %s x %s map units (%s)",
              failed$year, failed$filename,
              failed$resolution_x, failed$resolution_y,
              failed$failure_reason),
      collapse = "\n"
    )
    stop(
      "The 1-km preflight audit failed. No SOM model was run. ",
      "Check Input_Raster_Audit_All_Years.csv.\n", details
    )
  }

  message("Preflight passed: all nine source coefficient rasters are approximately 1 km.")
  audit
}

read_predictors <- function(year) {
  paths <- input_paths(year)
  rr <- lapply(paths, terra::rast)
  names(rr) <- names(paths)
  # terra::nlyr() may return a double in some terra versions.
  # Convert explicitly before using vapply() with integer(1).
  n_layers <- vapply(
    rr,
    function(x) as.integer(terra::nlyr(x)),
    integer(1)
  )
  if (any(n_layers != 1L)) {
    stop("Each input must have exactly one layer")
  }

  # ERI is the common 1-km template only after all nine native source rasters
  # have passed the preflight resolution audit.
  for (j in 2:3) {
    if (!terra::same.crs(rr[[1]], rr[[j]])) {
      message("Projecting 1-km predictor ", names(paths)[j], " in ", year,
              " to the ERI 1-km grid")
      rr[[j]] <- terra::project(rr[[j]], rr[[1]], method = "bilinear")
    } else if (!terra::compareGeom(rr[[1]], rr[[j]], stopOnError = FALSE)) {
      message("Aligning 1-km predictor ", names(paths)[j], " in ", year,
              " to the ERI 1-km grid")
      rr[[j]] <- terra::resample(rr[[j]], rr[[1]], method = "bilinear")
    }
  }

  s <- c(rr[[1]], rr[[2]], rr[[3]])
  if (!inherits(s, "SpatRaster") || terra::nlyr(s) != 3L) {
    stop("Failed to build the three-layer predictor raster")
  }
  names(s) <- names(paths)

  aligned_resolution <- terra::res(s)
  if (any(abs(aligned_resolution - expected_resolution_m) >
          resolution_tolerance_m)) {
    stop("Aligned SOM input grid is not 1 km in ", year,
         ". Actual resolution: ",
         paste(round(aligned_resolution, 4), collapse = " x "))
  }

  s
}

read_feature_matrix <- function(s) {
  x <- terra::values(s, mat = TRUE)
  if (!is.matrix(x)) x <- matrix(x, ncol = 3L)
  colnames(x) <- names(s)
  storage.mode(x) <- "double"
  x
}

valid_feature_rows <- function(x) {
  complete.cases(x) & rowSums(!is.finite(x)) == 0L
}

make_scaler <- function(x) {
  mu <- colMeans(x)
  sigma <- apply(x, 2L, stats::sd)
  if (any(!is.finite(mu)) || any(!is.finite(sigma)) || any(sigma <= 0)) {
    stop("Invalid scaling parameters")
  }
  list(mu = mu, sigma = sigma)
}

scale_features <- function(x, scaler) {
  sweep(sweep(as.matrix(x), 2L, scaler$mu, "-"), 2L, scaler$sigma, "/")
}

choose_two <- function(z) z * (z - 1) / 2

adjusted_rand_index <- function(a, b) {
  ok <- !is.na(a) & !is.na(b)
  a <- a[ok]
  b <- b[ok]
  if (length(a) < 2L) return(NA_real_)
  tab <- table(a, b)
  n <- sum(tab)
  a_pairs <- sum(choose_two(rowSums(tab)))
  b_pairs <- sum(choose_two(colSums(tab)))
  both <- sum(choose_two(tab))
  expectation <- a_pairs * b_pairs / choose_two(n)
  maximum <- (a_pairs + b_pairs) / 2
  if (abs(maximum - expectation) < 1e-12) return(1)
  (both - expectation) / (maximum - expectation)
}

permutations <- function(x) {
  if (length(x) == 1L) return(matrix(x, nrow = 1L))
  do.call(rbind, lapply(seq_along(x), function(j) {
    tail <- permutations(x[-j])
    cbind(rep(x[j], nrow(tail)), tail)
  }))
}

align_cluster_labels <- function(old, recent, k) {
  tab <- table(factor(old, levels = seq_len(k)),
               factor(recent, levels = seq_len(k)))
  ps <- permutations(seq_len(k))
  matching <- apply(ps, 1L, function(z) sum(tab[cbind(z, seq_len(k))]))
  best <- as.integer(ps[which.max(matching), ])
  list(new_to_original = best,
       matched_fraction = max(matching) / length(old),
       ari = adjusted_rand_index(old, recent),
       contingency = tab)
}

save_class_raster <- function(s, valid_indices, labels, filename, layer_name) {
  v <- rep(NA_integer_, terra::ncell(s))
  v[valid_indices] <- as.integer(labels)
  out <- terra::setValues(terra::rast(s[[1L]]), v)
  names(out) <- layer_name
  terra::writeRaster(out, filename, overwrite = TRUE,
                     datatype = "INT1U", NAflag = 255)
  invisible(filename)
}

response_profiles <- function(x, labels, year, k, method) {
  rows <- vector("list", k)
  for (group in seq_len(k)) {
    subset <- x[which(labels == group), , drop = FALSE]
    n_group <- nrow(subset)
    rec <- data.frame(
      year = year, k = k, method = method, cluster = group,
      n_pixels = n_group,
      percentage = 100 * n_group / nrow(x)
    )
    for (feature in colnames(x)) {
      z <- subset[, feature]
      rec[[paste0(feature, "_mean")]] <- if (n_group) mean(z) else NA_real_
      rec[[paste0(feature, "_median")]] <- if (n_group) median(z) else NA_real_
      rec[[paste0(feature, "_sd")]] <- if (n_group > 1L) sd(z) else NA_real_
      rec[[paste0(feature, "_positive_fraction")]] <- if (n_group) mean(z > 0) else NA_real_
      rec[[paste0(feature, "_negative_fraction")]] <- if (n_group) mean(z < 0) else NA_real_
    }
    rows[[group]] <- rec
  }
  do.call(rbind, rows)
}

run_year <- function(year) {
  message("--- Processing ", year, " ---")
  year_dir <- file.path(output_dir, as.character(year))
  dir.create(year_dir, showWarnings = FALSE, recursive = TRUE)
  s <- read_predictors(year)
  source_audit <- input_audit_all[input_audit_all$year == year, , drop = FALSE]
  write.csv(source_audit,
            file.path(year_dir, sprintf("Input_Raster_Audit_%d.csv", year)),
            row.names = FALSE)
  x <- read_feature_matrix(s)
  valid <- valid_feature_rows(x)
  indices <- which(valid)
  X <- x[valid, , drop = FALSE]
  n_valid <- nrow(X)
  if (n_valid < 100L) stop("Too few valid pixels in ", year)

  resolution <- terra::res(s)
  pixel_area <- if (!terra::is.lonlat(s)) prod(resolution) / 1e6 else NA_real_
  audit <- data.frame(
    year = year,
    input_resolution_x = resolution[1L],
    input_resolution_y = resolution[2L],
    expected_resolution_m = expected_resolution_m,
    resolution_check = "PASS",
    crs = terra::crs(s, proj = TRUE),
    n_total_cells = terra::ncell(s),
    n_valid_cells = n_valid,
    pixel_area_km2 = pixel_area,
    valid_area_km2 = n_valid * pixel_area
  )
  write.csv(audit, file.path(year_dir, sprintf("Raster_Audit_%d.csv", year)),
            row.names = FALSE)
  paths <- input_paths(year)
  inventory <- data.frame(
    year = year,
    feature = names(paths),
    filename = basename(paths),
    file_md5 = unname(tools::md5sum(paths)),
    stringsAsFactors = FALSE
  )
  write.csv(inventory, file.path(year_dir, sprintf("Input_MD5_%d.csv", year)),
            row.names = FALSE)

  # Keep this random-number sequence identical to the validated original workflow.
  set.seed(random_seed)
  n_train <- min(max_training_pixels, n_valid)
  training_idx <- sample.int(n_valid, n_train)
  training <- X[training_idx, , drop = FALSE]
  scaler <- make_scaler(training)
  training_scaled <- scale_features(training, scaler)
  X_scaled <- scale_features(X, scaler)
  som_grid <- kohonen::somgrid(
    xdim = som_grid_x, ydim = som_grid_y, topo = som_grid_topology
  )
  som_model <- kohonen::som(
    training_scaled,
    grid = som_grid,
    rlen = som_training_length,
    alpha = som_learning_rate,
    keep.data = TRUE
  )
  codebook <- as.matrix(som_model$codes[[1L]])
  colnames(codebook) <- colnames(X)
  unit <- as.integer(kohonen::map(som_model, newdata = X_scaled)$unit.classif)
  if (length(unit) != n_valid || anyNA(unit)) {
    stop("SOM unit assignment failed in year ", year)
  }

  # Fixed K=6 analytical solution, before diagnostic runs use additional random numbers.
  original_k6 <- stats::kmeans(
    codebook, centers = selected_k, nstart = original_kmeans_nstart
  )
  original_labels <- original_k6$cluster[unit]
  saveRDS(list(
    year = year, som_model = som_model,
    kmeans_model = original_k6,
    scaler = scaler,
    features = colnames(X),
    seed = random_seed
  ), file.path(year_dir, sprintf("SOM_K6_Model_%d.rds", year)))
  save_class_raster(
    s, indices, original_labels,
    file.path(year_dir, sprintf("SOM_K6_Raw_%d.tif", year)), "raw_cluster"
  )
  write.csv(response_profiles(X, original_labels, year, selected_k, "original_k6"),
            file.path(year_dir, sprintf("Original_K6_Response_Profiles_%d.csv", year)),
            row.names = FALSE)

  distance <- stats::dist(codebook)
  candidate_models <- list()
  candidate_scores <- vector("list", length(candidate_k))
  for (i in seq_along(candidate_k)) {
    k <- candidate_k[i]
    set.seed(random_seed + year * 100L + k)
    km <- stats::kmeans(codebook, centers = k,
                        nstart = validation_kmeans_nstart, iter.max = 200L)
    candidate_models[[as.character(k)]] <- km
    pixel_labels <- km$cluster[unit]
    silhouette <- cluster::silhouette(km$cluster, distance)
    candidate_scores[[i]] <- data.frame(
      year = year, k = k,
      silhouette = mean(silhouette[, "sil_width"]),
      withinss = km$tot.withinss,
      between_total_ratio = km$betweenss / km$totss,
      min_units_per_cluster = min(tabulate(km$cluster, nbins = k)),
      min_pixels_per_cluster = min(tabulate(pixel_labels, nbins = k)),
      min_pixel_share_pct = 100 * min(tabulate(pixel_labels, nbins = k)) / n_valid
    )
    if (k %in% c(5L, 6L)) {
      write.csv(response_profiles(X, pixel_labels, year, k, "candidate_kmeans"),
                file.path(year_dir, sprintf("K%d_Response_Profiles_%d.csv", k, year)),
                row.names = FALSE)
    }
  }
  scores <- do.call(rbind, candidate_scores)
  write.csv(scores, file.path(year_dir, sprintf("Candidate_K_%d.csv", year)),
            row.names = FALSE)
  if (5L %in% candidate_k && 6L %in% candidate_k) {
    labels5 <- candidate_models[["5"]]$cluster[unit]
    labels6 <- candidate_models[["6"]]$cluster[unit]
    overlap <- as.data.frame(table(K5 = labels5, K6 = labels6))
    names(overlap)[3L] <- "n_pixels"
    overlap$year <- year
    write.csv(overlap, file.path(year_dir, sprintf("K5_vs_K6_Overlap_%d.csv", year)),
              row.names = FALSE)
  }

  stability <- do.call(rbind, lapply(seq_len(kmeans_stability_repeats), function(i) {
    set.seed(random_seed + 10000L + year * 100L + i)
    trial <- stats::kmeans(codebook, centers = selected_k,
                           nstart = 10L, iter.max = 200L)
    data.frame(
      year = year, run = i,
      ari_codebook = adjusted_rand_index(original_k6$cluster, trial$cluster),
      ari_pixels = adjusted_rand_index(original_labels, trial$cluster[unit]),
      withinss = trial$tot.withinss
    )
  }))
  write.csv(stability,
            file.path(year_dir, sprintf("Kmeans_Initialization_Stability_%d.csv", year)),
            row.names = FALSE)

  png(file.path(year_dir, sprintf("Candidate_K_Diagnostics_%d.png", year)),
      width = 1400, height = 650, res = 150)
  oldpar <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
  plot(scores$k, scores$silhouette, type = "b", pch = 19,
       xlab = "Number of clusters", ylab = "Mean silhouette width",
       main = paste(year, "SOM codebook"))
  abline(v = selected_k, lty = 2)
  plot(scores$k, scores$withinss, type = "b", pch = 19,
       xlab = "Number of clusters", ylab = "Within-cluster sum of squares")
  abline(v = selected_k, lty = 2)
  par(oldpar)
  dev.off()

  chosen <- scores[scores$k == selected_k, , drop = FALSE]
  summary <- data.frame(
    year = year,
    valid_pixels = n_valid,
    best_silhouette_k = scores$k[which.max(scores$silhouette)],
    selected_k = selected_k,
    selected_silhouette = chosen$silhouette,
    selected_withinss = chosen$withinss,
    mean_initialization_ari = mean(stability$ari_pixels)
  )
  write.csv(summary,
            file.path(year_dir, sprintf("Validation_Summary_%d.csv", year)),
            row.names = FALSE)
  message("Completed ", year, ": ", n_valid, " valid cells, ",
          "K=6 silhouette=", round(chosen$silhouette, 4))
  list(summary = summary, scores = scores, audit = audit,
       source_audit = source_audit)
}

# Audit all nine native coefficient rasters before starting any SOM training.
input_audit_all <- audit_all_source_rasters()

results <- lapply(years, run_year)
combined_summary <- do.call(rbind, lapply(results, function(z) z$summary))
combined_scores <- do.call(rbind, lapply(results, function(z) z$scores))
combined_audit <- do.call(rbind, lapply(results, function(z) z$audit))
combined_source_audit <- input_audit_all
write.csv(combined_summary, file.path(output_dir, "Validation_Summary_All_Years.csv"),
          row.names = FALSE)
write.csv(combined_scores, file.path(output_dir, "Candidate_K_All_Years.csv"),
          row.names = FALSE)
write.csv(combined_audit, file.path(output_dir, "Raster_Audit_All_Years.csv"),
          row.names = FALSE)
write.csv(combined_source_audit,
          file.path(output_dir, "Input_Raster_Audit_All_Years.csv"),
          row.names = FALSE)
capture.output(sessionInfo(), file = file.path(output_dir, "R_Session_Info.txt"))
message("Completed. Outputs saved to: ", normalizePath(output_dir, winslash = "/"))
