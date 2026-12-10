testthat::skip_if_not_installed("SomaDataIO")

# SomaDataIO ships its own example soma_adat, which exercises the same code
# paths as the 24 MB .adat the suite used to read from EXAMPLES/soma/.
dat <- SomaDataIO::example_data
data1 <- soma_all_output(dat)

test_that("SomaScan import keeps only unique biological samples", {
  expect_true(all(grepl("Sample", data1$condition$SampleType, ignore.case = TRUE)))
  expect_identical(anyDuplicated(data1$condition$SampleID), 0L)
  expect_equal(data1$number_samples, nrow(data1$condition))
})


test_that("create se object from somascan data without filtering", {
  soma_pro <- create_se_from_soma(dat, filter = FALSE)
  soma_imputed <- impute(soma_pro, 0)
  DE <- do_limma_binary(
    soma_imputed,
    condition = "Sex",
    control_group = "F",
    treatment_group = "M",
    covariates = NULL
  )
  p <- plot_volcano(DE, label_col = "Genes")
  expect_s4_class(soma_pro, "SummarizedExperiment")
})

test_that("create se object from somascan data with filtering", {
  soma_pro <- create_se_from_soma(dat, filter = TRUE)
  soma_filtered <- filter_by_detection_rate(soma_pro, 0, 0)
  DE <- do_limma_binary(
    soma_filtered,
    condition = "Sex",
    control_group = "F",
    treatment_group = "M",
    covariates = NULL
  )
  p <- plot_volcano(DE, label_col = "Genes")
  expect_s4_class(soma_pro, "SummarizedExperiment")
  expect_true("detected" %in% SummarizedExperiment::assayNames(soma_pro))
  expect_identical(
    SummarizedExperiment::assay(soma_pro),
    SummarizedExperiment::assay(create_se_from_soma(dat, filter = FALSE))
  )
})
