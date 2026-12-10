batch02_se <- function(x) {
  colnames(x) <- paste0("S", seq_len(ncol(x)))
  SummarizedExperiment::SummarizedExperiment(assays = list(intensity = x))
}

test_that("counts and percent filtering exclude infinite measurements", {
  se <- batch02_se(matrix(c(1, Inf, NA, 2), 2))
  expect_equal(unname(ProtPipe2::get_pg_counts(se)$Protein_Groups), c(1, 1))
  expect_equal(nrow(ProtPipe2::filter_proteins_by_percent(se, 100)), 0L)
  expect_error(ProtPipe2::filter_proteins_by_percent(se, NA_real_), "percent")
  expect_error(ProtPipe2::apply_min_intensity(se, NA_real_), "lod")
})

test_that("single sample outlier filtering retains the sample", {
  se <- batch02_se(matrix(c(1, NA), 2))
  expect_equal(dim(ProtPipe2::filter_outlier_samples(se)), dim(se))
  expect_error(ProtPipe2::filter_outlier_samples(se, -1), "sds")
})

test_that("all missing duplicate groups retain one representative", {
  se <- batch02_se(matrix(NA_real_, 2, 2))
  SummarizedExperiment::rowData(se)$Gene <- c("A", "A")
  expect_equal(nrow(ProtPipe2::filter_unique_proteins(se, "Gene")), 1L)
})

test_that("overlap requires one finite measurement in each group", {
  se <- batch02_se(matrix(c(1, 1, NA, NA, 2, NA, NA, NA), 2))
  SummarizedExperiment::colData(se)$Group <- c("A", "A", "B", "B")
  expect_equal(nrow(ProtPipe2::filter_overlap(se, "Group")), 1L)
  SummarizedExperiment::colData(se)$Group[1] <- NA_character_
  expect_error(ProtPipe2::filter_overlap(se, "Group"), "missing or empty")
})

test_that("normalization preserves valid linear calculations and rejects invalid centers", {
  se <- batch02_se(matrix(c(1, 3, 2, 6), 2))
  for (fun in list(ProtPipe2::mean_normalize, ProtPipe2::median_normalize)) {
    expect_equal(unname(SummarizedExperiment::assay(fun(se))), matrix(c(1.5, 4.5, 1.5, 4.5), 2))
    bad <- batch02_se(matrix(c(0, 0, 2, 6), 2))
    expect_error(fun(bad), "positive sample centers")
    bad <- batch02_se(matrix(c(NA, NA, 2, 6), 2))
    expect_error(fun(bad), "finite sample centers")
  }
})

test_that("undefined z scores are missing rather than NaN", {
  se <- batch02_se(matrix(c(2, 1, 2, 3), 2))
  result <- SummarizedExperiment::assay(ProtPipe2::z_score(se))
  expect_true(all(is.na(result[1, ])))
  expect_false(any(is.nan(result)))
  expect_equal(unname(result[2, ]), c(-1, 1) / sqrt(2))
})

test_that("detection filtering rejects an empty sample selection", {
  se <- batch02_se(matrix(c(1, NA, NA, 2), 2))
  expect_error(ProtPipe2::filter_by_detection_rate(se, 50, 100), "No samples")
})


test_that("group-wise filtering retains condition-specific proteins", {
  x <- rbind(c(1, 2, 3, 4, 5), c(1, 2, NA, NA, NA),
             c(NA, NA, 1, 2, NA), c(NA, NA, 1, NA, NA),
             rep(NA_real_, 5))
  rownames(x) <- paste0("P", seq_len(nrow(x)))
  se <- batch02_se(x)
  SummarizedExperiment::colData(se)$Group <- c("A", "A", "B", "B", "B")
  f <- ProtPipe2::filter_proteins_by_percent
  expect_equal(rownames(f(se, 50, "Group", "any")), c("P1", "P2", "P3"))
  expect_equal(rownames(f(se, 50, "Group", "all")), "P1")
  expect_equal(rownames(f(se, 50)), "P1")
  expect_equal(rownames(f(se, 100, "Group", "any")), c("P1", "P2"))
  expect_equal(nrow(f(se, 0, "Group", "any")), 5L)
  expect_error(f(se, 50, mode = "any"), "condition_name")
  expect_error(f(se, 50, "Group", "invalid"), "mode")
  SummarizedExperiment::colData(se)$Group[1] <- NA_character_
  expect_error(f(se, 50, "Group", "any"), "missing or empty")
})
