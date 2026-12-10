test_that("protein group count helpers return expected shapes", {
  se <- load_basic_se()

  pg_counts <- ProtPipe2::get_pg_counts(se)
  expect_s3_class(pg_counts, "data.frame")
  expect_equal(dim(pg_counts), c(ncol(se), 2))

  expect_s3_class(ProtPipe2::plot_pg_counts(se), "ggplot")
  expect_s3_class(ProtPipe2::plot_pg_counts(se, condition = "base_condition"), "ggplot")
})

test_that("intensity and CV QC plots run on the example dataset", {
  se <- load_basic_se()

  if (exists("dat_long", envir = .GlobalEnv, inherits = FALSE)) {
    rm("dat_long", envir = .GlobalEnv)
  }

  cvs <- ProtPipe2::get_CVs(se, condition = "base_condition")
  expect_s3_class(cvs, "data.frame")
  expect_true(all(c("Protein", "CV", "Condition") %in% names(cvs)))

  intensity_plot <- ProtPipe2::plot_pg_intensities(se)
  expect_s3_class(intensity_plot, "ggplot")
  expect_s3_class(intensity_plot$facet, "FacetNull")

  density_plot <- ProtPipe2::plot_pg_intensity_density(se)
  expect_s3_class(density_plot, "ggplot")
  expect_identical(intensity_plot$labels$y, "Log10 Protein Intensity")
  expect_equal(length(intensity_plot$layers), 3)
  expect_s3_class(intensity_plot$layers[[1]]$geom, "GeomBoxplot")
  expect_s3_class(intensity_plot$layers[[2]]$geom, "GeomBoxplot")
  expect_s3_class(intensity_plot$layers[[3]]$geom, "GeomHline")
  expect_false(exists("dat_long", envir = .GlobalEnv, inherits = FALSE))
  expect_s3_class(
    ProtPipe2::plot_CVs(
      se, condition = "base_condition", min_samples = 2
    ),
    "ggplot"
  )
})

test_that("create_se retains sample-name replicate grouping with metadata", {
  data <- data.frame(
    Protein = c("P1", "P2"),
    Control_1 = c(10, 20),
    Control_2 = c(12, 22),
    Treated_1 = c(15, 25),
    Treated_2 = c(18, 28),
    check.names = FALSE
  )
  metadata <- data.frame(
    SampleID = c("Control_1", "Control_2", "Treated_1", "Treated_2"),
    Batch = c("A", "B", "A", "B")
  )

  se <- ProtPipe2::create_se(
    data, intensity_cols = 2:5, sample_metadata = metadata
  )

  expect_identical(
    as.character(SummarizedExperiment::colData(se)$base_condition),
    c("Control", "Control", "Treated", "Treated")
  )
  expect_s3_class(
    ProtPipe2::plot_CVs(se, condition = "base_condition"), "ggplot"
  )
})

test_that("sample correlation helpers return expected shapes", {
  se <- load_basic_se()

  cors <- ProtPipe2::get_sample_correlation(se)
  expect_s3_class(cors, "data.frame")
  expect_equal(dim(cors), c(ncol(se) ^ 2, 3))

  p <- ProtPipe2::plot_correlation_heatmap(se)
  expect_s3_class(p, "ggplot")
})

test_that("sample correlation output removes undefined pairwise values", {
  dat <- data.frame(
    Protein = c("P1", "P2", "P3"),
    S1 = c(1, 2, 3),
    S2 = c(NA_real_, NA_real_, 4)
  )
  se <- ProtPipe2::create_se(dat, intensity_cols = 2:3)
  cors <- suppressWarnings(ProtPipe2::get_sample_correlation(se))
  expect_false(anyNA(cors$Spearman))
})


test_that("linear CV retains insufficient and zero-mean protein-group rows", {
  dat <- data.frame(Protein = c("P1", "P2", "P3"),
                    A_1 = c(10, NA, 0), A_2 = c(12, 5, 0),
                    B_1 = c(20, 10, 0))
  se <- ProtPipe2::create_se(dat, intensity_cols = 2:4)
  cv <- ProtPipe2::get_CVs(se, "base_condition")
  expect_equal(nrow(cv), 6L)
  expect_equal(cv$CV[cv$Condition == "A" & cv$Protein == "P1"],
               100 * stats::sd(c(10, 12)) / 11)
  expect_equal(sum(is.na(cv$CV)), 5L)
  expect_error(ProtPipe2::get_CVs(se, "base_condition", 1), "at least 2")
  expect_error(ProtPipe2::get_CVs(ProtPipe2::log2_transform(se),
                                 "base_condition"), "linear-scale")
  expect_s3_class(ProtPipe2::plot_CVs(se[, 3, drop = FALSE], "base_condition"), "ggplot")
  imputed <- ProtPipe2::impute_min(se, 0)
  expect_equal(ProtPipe2::get_CVs(imputed, "base_condition"), cv)
})
