test_that("threshold-based filtering records processing steps", {
  se <- load_basic_se()
  filtered <- ProtPipe2::apply_min_intensity(se, 1000)

  expect_true(ProtPipe2::has_step(filtered, "apply_min_intensity"))
  expect_gt(sum(is.na(SummarizedExperiment::assay(filtered))),
            sum(is.na(SummarizedExperiment::assay(se))))
})

test_that("LOD filtering masks values below the per-protein threshold", {
  se <- load_basic_se()
  SummarizedExperiment::rowData(se)$Buffer <- matrixStats::rowMeans2(
    SummarizedExperiment::assay(se),
    na.rm = TRUE
  )

  filtered <- ProtPipe2::lod_filter(se, lod_col = "Buffer")

  expect_true(ProtPipe2::has_step(filtered, "lod_filter"))
  expect_gt(sum(is.na(SummarizedExperiment::assay(filtered))),
            sum(is.na(SummarizedExperiment::assay(se))))
})

test_that("row and sample filters preserve object validity", {
  se <- load_basic_se()

  deduped <- ProtPipe2::filter_unique_proteins(se, "PG.Genes")
  percent_filtered <- ProtPipe2::filter_proteins_by_percent(se, 50)
  outlier_filtered <- ProtPipe2::filter_outlier_samples(percent_filtered, sds = 3)
  overlap_filtered <- ProtPipe2::filter_overlap(se, condition_name = "base_condition")

  expect_true(ProtPipe2::has_step(deduped, "filter_unique_proteins"))
  expect_true(ProtPipe2::has_step(percent_filtered, "filter_proteins_by_percent"))
  expect_true(ProtPipe2::has_step(outlier_filtered, "filter_outlier_samples"))
  expect_true(ProtPipe2::has_step(overlap_filtered, "filter_overlap"))

  expect_lte(nrow(deduped), nrow(se))
  expect_lte(nrow(percent_filtered), nrow(se))
  expect_lte(nrow(overlap_filtered), nrow(se))
  expect_lte(ncol(outlier_filtered), ncol(percent_filtered))
})

test_that("explicit sample exclusion preserves alignment and is logged", {
  se <- load_basic_se()
  removed <- colnames(se)[1:2]
  filtered <- ProtPipe2::exclude_samples(se, removed)

  expect_identical(colnames(filtered), setdiff(colnames(se), removed))
  expect_equal(nrow(filtered), nrow(se))
  expect_true(ProtPipe2::has_step(filtered, "exclude_samples"))
  expect_error(
    ProtPipe2::exclude_samples(se, colnames(se)),
    "At least one sample"
  )
})

test_that("detection-rate filtering preserves measured values", {
  dat <- data.frame(
    Protein = paste0("P", 1:4),
    S1 = c(1, 2, 3, 4),
    S2 = c(5, 6, 7, 8),
    S3 = c(9, 10, 11, 12)
  )
  se <- ProtPipe2::create_se(dat, intensity_cols = 2:4)
  detected <- matrix(
    c(TRUE, TRUE, TRUE,
      TRUE, TRUE, FALSE,
      TRUE, FALSE, FALSE,
      FALSE, FALSE, FALSE),
    nrow = 4, byrow = TRUE,
    dimnames = dimnames(SummarizedExperiment::assay(se))
  )
  SummarizedExperiment::assays(se)[["detected"]] <- detected
  before <- SummarizedExperiment::assay(se)

  filtered <- ProtPipe2::filter_by_detection_rate(
    se, feature_percent = 60, sample_percent = 75
  )

  expect_equal(dim(filtered), c(2, 2))
  expect_identical(SummarizedExperiment::assay(filtered), before[1:2, 1:2])
  expect_false(anyNA(SummarizedExperiment::assay(filtered)))
  expect_true(ProtPipe2::has_step(filtered, "filter_by_detection_rate"))
  detection_plot <- ProtPipe2::plot_detection_rates(se, 60, 75)
  expect_s3_class(detection_plot, "ggplot")
  component_plots <- attr(detection_plot, "protpipe_detection_plots")
  expect_named(component_plots, c("protein", "sample"))
  expect_identical(
    component_plots$protein$labels$x,
    "Protein detection rate (%)"
  )
  expect_identical(
    component_plots$protein$labels$y,
    "Number of proteins"
  )
  expect_identical(component_plots$sample$labels$x, "Sample detection rate (%)")
  expect_identical(component_plots$sample$labels$y, "Number of samples")
})

test_that("generic matrices use nonmissing finite values for detection", {
  expect_identical(formals(ProtPipe2::filter_by_detection_rate)$feature_percent, 10)
  expect_identical(formals(ProtPipe2::filter_by_detection_rate)$sample_percent, 10)
  expect_identical(formals(ProtPipe2::plot_detection_rates)$feature_percent, 10)
  expect_identical(formals(ProtPipe2::plot_detection_rates)$sample_percent, 10)

  dat <- data.frame(
    Protein = c("P1", "P2", "P3"),
    S1 = c(1, 2, NA_real_),
    S2 = c(1, NA_real_, NA_real_),
    S3 = c(1, 2, 3)
  )
  se <- ProtPipe2::create_se(dat, intensity_cols = 2:4)
  rates <- ProtPipe2::get_detection_rates(se, feature_percent = 60)

  expect_equal(rates$detection_rate[rates$level == "Feature"], c(100, 2 / 3 * 100, 1 / 3 * 100))
  filtered <- ProtPipe2::filter_by_detection_rate(se, 60, 75)
  expect_equal(dim(filtered), c(2, 2))
})

test_that("normalization and transformation methods log their processing steps", {
  se <- load_basic_se()

  z <- ProtPipe2::z_score(se)
  mean_norm <- ProtPipe2::mean_normalize(se)
  median_norm <- ProtPipe2::median_normalize(se)
  log2_se <- ProtPipe2::log2_transform(se)

  expect_true(ProtPipe2::has_step(z, "z_score"))
  expect_true(ProtPipe2::has_step(mean_norm, "mean_normalize"))
  expect_true(ProtPipe2::has_step(median_norm, "median_normalize"))
  expect_true(ProtPipe2::has_step(log2_se, "log2_transform"))
  expect_equal(dim(z), dim(se))
  expect_equal(dim(mean_norm), dim(se))
  expect_equal(dim(median_norm), dim(se))
  expect_equal(dim(log2_se), dim(se))
})

test_that("mean and median normalization center log2-scaled assays additively", {
  se <- ProtPipe2::log2_transform(load_basic_se())
  median_norm <- ProtPipe2::median_normalize(se)
  mean_norm <- ProtPipe2::mean_normalize(se)

  expect_equal(
    diff(range(apply(SummarizedExperiment::assay(median_norm), 2, median, na.rm = TRUE))),
    0,
    tolerance = 1e-10
  )
  expect_equal(
    diff(range(apply(SummarizedExperiment::assay(mean_norm), 2, mean, na.rm = TRUE))),
    0,
    tolerance = 1e-10
  )
})

test_that("imputation methods record their processing steps", {
  se <- load_basic_se()

  imputed_fixed <- ProtPipe2::impute(se, 5)
  imputed_min <- ProtPipe2::impute_min(se, 0.5)
  imputed_dist <- ProtPipe2::impute_left_dist(se, seed = 123)
  imputed_mean <- ProtPipe2::impute_mean(se)
  imputed_median <- ProtPipe2::impute_median(se)

  expect_true(ProtPipe2::has_step(imputed_fixed, "impute"))
  expect_true(ProtPipe2::has_step(imputed_min, "impute_min"))
  expect_true(ProtPipe2::has_step(imputed_dist, "impute_left_dist"))
  expect_true(ProtPipe2::has_step(imputed_mean, "impute_mean"))
  expect_true(ProtPipe2::has_step(imputed_median, "impute_median"))
  expect_false(anyNA(SummarizedExperiment::assay(imputed_fixed)))
  expect_false(anyNA(SummarizedExperiment::assay(imputed_mean)))
  expect_false(anyNA(SummarizedExperiment::assay(imputed_median)))
})

test_that("stochastic imputation records and obeys its seed", {
  se <- load_basic_se()
  first <- ProtPipe2::impute_left_dist(se, seed = 77)
  second <- ProtPipe2::impute_left_dist(se, seed = 77)
  expect_identical(
    SummarizedExperiment::assay(first),
    SummarizedExperiment::assay(second)
  )
  log <- S4Vectors::metadata(first)$processing_log
  expect_equal(log[[length(log)]]$parameters$seed, 77)
})

test_that("all stochastic imputation methods default to seed 666", {
  expect_identical(formals(ProtPipe2::impute_left_dist)$seed, 666)
  expect_identical(formals(ProtPipe2::impute_knn)$seed, 666)
  expect_identical(formals(ProtPipe2::impute_random_forest)$seed, 666)
})

test_that("optional dependency checks provide actionable error messages", {
  
  # Check an available dependency
  expect_true(
    ProtPipe2:::protpipe_require_packages(
      "stats",
      feature = "Test feature"
    )
  )
  
  # Check an unavailable dependency
  expect_error(
    ProtPipe2:::protpipe_require_packages(
      "ProtPipe2NonexistentPackageForTesting",
      feature = "Test feature"
    ),
    "Test feature requires.*ProtPipe2NonexistentPackageForTesting"
  )
  
  # Check optional imputation backends when unavailable
  if (!requireNamespace("impute", quietly = TRUE)) {
    se <- load_basic_se()
    
    expect_error(
      ProtPipe2::impute_knn(se),
      "requires.*impute"
    )
  }
  
  if (!requireNamespace("missForest", quietly = TRUE)) {
    se <- load_basic_se()
    
    expect_error(
      ProtPipe2::impute_random_forest(se),
      "requires.*missForest"
    )
  }
  
})

small_imputation_se <- function() {
  values <- matrix(as.numeric(seq_len(60)), nrow = 10, ncol = 6)
  values[cbind(1:3, 1:3)] <- NA_real_
  dat <- data.frame(Protein = paste0("P", seq_len(nrow(values))), values)
  names(dat)[-1] <- paste0("S", seq_len(ncol(values)))
  ProtPipe2::create_se(dat, intensity_cols = 2:7)
}

test_that("KNN imputation fills only genuinely missing values", {
  skip_if_not_installed("impute")
  se <- small_imputation_se()
  original <- SummarizedExperiment::assay(se)
  result <- ProtPipe2::impute_knn(se, k = 3, rowmax = 1, colmax = 1, seed = 17)
  observed <- SummarizedExperiment::assay(result)
  expect_false(anyNA(observed))
  expect_equal(observed[!is.na(original)], original[!is.na(original)])
  expect_true(ProtPipe2::has_step(result, "impute_knn"))
})

test_that("random-forest imputation is seeded and preserves observed values", {
  skip_if_not_installed("missForest")
  se <- small_imputation_se()
  original <- SummarizedExperiment::assay(se)
  first <- ProtPipe2::impute_random_forest(se, ntree = 5, maxiter = 2, seed = 17)
  second <- ProtPipe2::impute_random_forest(se, ntree = 5, maxiter = 2, seed = 17)
  first_assay <- SummarizedExperiment::assay(first)
  expect_identical(first_assay, SummarizedExperiment::assay(second))
  expect_false(anyNA(first_assay))
  expect_equal(first_assay[!is.na(original)], original[!is.na(original)])
  expect_true(ProtPipe2::has_step(first, "impute_random_forest"))
})

test_that("imputation preserves valid negative values on log2-scaled assays", {
  dat <- data.frame(
    Protein = c("P1", "P2"),
    S1 = c(-2.5, 1.0),
    S2 = c(-1.0, NA_real_),
    S3 = c(NA_real_, 3.0)
  )
  se <- ProtPipe2::create_se(dat, creation_method = "Olink")
  original <- SummarizedExperiment::assay(se)
  negative <- !is.na(original) & original < 0

  outputs <- list(
    ProtPipe2::impute(se, 0),
    ProtPipe2::impute_min(se),
    ProtPipe2::impute_left_dist(se, seed = 1, method = "protein"),
    ProtPipe2::impute_mean(se),
    ProtPipe2::impute_median(se)
  )

  for (out in outputs) {
    observed <- SummarizedExperiment::assay(out)
    expect_equal(observed[negative], original[negative])
    expect_false(anyNA(observed))
  }

  # A down-shifted draw may legitimately fall below zero on a log2 scale.
  shifted <- ProtPipe2::impute_left_dist(se, shift = 10, scale = 0, seed = 1, method = "protein")
  expect_lt(SummarizedExperiment::assay(shifted)[1, 3], 0)
})

test_that("generate_preprocessing_report writes a markdown file", {
  se <- ProtPipe2::log2_transform(load_basic_se())
  report <- tempfile(fileext = ".md")
  on.exit(unlink(report), add = TRUE)

  out <- ProtPipe2::generate_preprocessing_report(se, output_file = report)

  expect_equal(out, report)
  expect_true(file.exists(report))
  expect_match(paste(readLines(report), collapse = "\n"), "log2_transform")
})

test_that("export_protpipe_results writes a reproducible analysis bundle", {
  se <- ProtPipe2::log2_transform(load_basic_se())
  out_dir <- tempfile("protpipe-export-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  dir.create(out_dir)

  paths <- ProtPipe2::export_protpipe_results(se, output_dir = out_dir)

  expect_named(paths, c("abundance", "features", "samples", "report", "analysis"))
  expect_true(all(file.exists(paths)))
  expect_s4_class(readRDS(paths[["analysis"]]), "SummarizedExperiment")
  expect_match(paste(readLines(paths[["report"]]), collapse = "\n"), "log2_transform")
})

test_that("log2_transform correctly transforms intensity values", {
  
  mat <- matrix(
    c(0, 1, 3, 7, 15, NA_real_),
    nrow = 3,
    dimnames = list(
      paste0("Protein", 1:3),
      paste0("Sample", 1:2)
    )
  )
  
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(intensity = mat)
  )
  
  result <- ProtPipe2::log2_transform(se)
  
  observed <- SummarizedExperiment::assay(result)
  
  expected <- matrix(
    c(0, 1, 2, 3, 4, NA_real_),
    nrow = 3,
    dimnames = dimnames(mat)
  )
  
  # Check output class
  expect_s4_class(result, "SummarizedExperiment")
  
  # Check numerical correctness
  expect_equal(observed, expected)
  
  # Check missing values
  expect_identical(is.na(observed), is.na(mat))
  
  # Check dimensions and identifiers
  expect_identical(dim(result), dim(se))
  expect_identical(dimnames(result), dimnames(se))
  
  # Check processing history
  expect_true(
    ProtPipe2::has_step(result, "log2_transform")
  )
  
  # Ensure the original object is unchanged
  expect_equal(
    SummarizedExperiment::assay(se),
    mat
  )
})
test_that("export rejects path-like prefixes and avoids duplicate sample IDs", {
  se <- load_basic_se()
  folder <- tempfile()
  dir.create(folder)
  on.exit(unlink(folder, recursive=TRUE), add=TRUE)
  expect_error(ProtPipe2::export_protpipe_results(se, folder, "../escape"), "prefix")
  expect_warning(paths <- ProtPipe2::export_protpipe_results(se, folder),
                 "No processing log found")
  samples <- utils::read.delim(paths[["samples"]], check.names=FALSE)
  expect_equal(sum(names(samples)=="SampleID"), 1)
  expect_identical(as.character(samples$SampleID), colnames(se))
})
