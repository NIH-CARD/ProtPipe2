testthat::skip_if_not_installed("OlinkAnalyze")

# OlinkAnalyze ships npx_data1 itself; it is identical to the NPX export the
# suite used to read from EXAMPLES/olink/npx_data1.csv. The manifest is
# ProtPipe-specific, so it lives in inst/extdata.
npx <- OlinkAnalyze::npx_data1
meta <- read.delim(extdata_path("manifest.tsv"), sep = "\t")
out <- olink_all_output(npx)

test_that("Olink import retains all samples when QC filtering is disabled", {
  
  dat_pro <- create_se_from_olink(
    npx, meta, filter = FALSE
  )
  
  expected_samples <- make.names(
    unique(as.character(npx$SampleID)),
    unique = TRUE
  )
  
  expect_s4_class(dat_pro, "SummarizedExperiment")
  
  expect_equal(ncol(dat_pro), length(expected_samples))
  expect_equal(nrow(dat_pro), 184L)
  
  expect_setequal(colnames(dat_pro), expected_samples)
  
  expect_identical(
    colnames(dat_pro),
    rownames(SummarizedExperiment::colData(dat_pro))
  )
  
  expect_true(
    "detected" %in% SummarizedExperiment::assayNames(dat_pro)
  )
  
  expect_true(
    ProtPipe2::has_step(dat_pro, "log2_transform")
  )
  
  expect_false(
    anyNA(SummarizedExperiment::assay(dat_pro))
  )
  
  expect_true(methods::validObject(dat_pro))
  
})


test_that("Olink import excludes QC-warning samples when filtering is enabled", {
  
  dat_pro <- create_se_from_olink(
    npx, meta, filter = TRUE
  )
  
  qc <- toupper(trimws(as.character(npx$QC_Warning)))
  
  excluded_samples <- unique(
    as.character(npx$SampleID)[
      is.na(qc) | qc != "PASS"
    ]
  )
  
  expected_samples <- make.names(
    setdiff(
      unique(as.character(npx$SampleID)),
      excluded_samples
    ),
    unique = TRUE
  )
  
  expect_s4_class(dat_pro, "SummarizedExperiment")
  
  expect_equal(ncol(dat_pro), length(expected_samples))
  expect_equal(nrow(dat_pro), 184L)
  
  expect_setequal(colnames(dat_pro), expected_samples)
  
  expect_false(
    any(make.names(excluded_samples) %in% colnames(dat_pro))
  )
  
  expect_identical(
    colnames(dat_pro),
    rownames(SummarizedExperiment::colData(dat_pro))
  )
  
  expect_true(
    "detected" %in% SummarizedExperiment::assayNames(dat_pro)
  )
  
  expect_true(methods::validObject(dat_pro))
  
  # QC filtering must not modify retained NPX values
  unfiltered <- create_se_from_olink(
    npx, meta, filter = FALSE
  )
  
  # Match protein features using OlinkID
  filtered_ids <- as.character(
    SummarizedExperiment::rowData(dat_pro)$OlinkID
  )
  
  unfiltered_ids <- as.character(
    SummarizedExperiment::rowData(unfiltered)$OlinkID
  )
  
  # Verify protein identifiers are valid and unique
  expect_length(filtered_ids, nrow(dat_pro))
  expect_length(unfiltered_ids, nrow(unfiltered))
  
  expect_false(anyNA(filtered_ids))
  expect_false(anyNA(unfiltered_ids))
  
  expect_equal(anyDuplicated(filtered_ids), 0L)
  expect_equal(anyDuplicated(unfiltered_ids), 0L)
  
  # Align proteins and samples
  row_idx <- match(filtered_ids, unfiltered_ids)
  
  col_idx <- match(
    colnames(dat_pro),
    colnames(unfiltered)
  )
  
  expect_false(anyNA(row_idx))
  expect_false(anyNA(col_idx))
  
  # Compare retained NPX values
  expect_equal(
    unname(SummarizedExperiment::assay(dat_pro)),
    unname(
      SummarizedExperiment::assay(unfiltered)[
        row_idx,
        col_idx,
        drop = FALSE
      ]
    )
  )
  
})

test_that("Olink NPX is not log2 transformed again by downstream analysis", {
  dat_pro <- create_se_from_olink(npx, meta, filter = FALSE)

  # NPX already is a log2 scale, so import must record the step...
  expect_true(ProtPipe2::has_step(dat_pro, "log2_transform"))

  # ...and the negative NPX values that log2(x + 1) would turn into NaN
  # must survive untouched.
  before <- SummarizedExperiment::assay(dat_pro)
  expect_true(any(before < 0, na.rm = TRUE))
  expect_false(any(is.nan(before)))

  imputed <- ProtPipe2::impute(dat_pro, 0)
  DE <- ProtPipe2::do_limma_binary(
    imputed,
    condition = "Condition",
    control_group = "Control",
    treatment_group = "TreatmentA",
    covariates = NULL
  )

  sample_col <- intersect(colnames(DE), colnames(before))[1]
  expect_equal(
    sort(DE[[sample_col]]),
    sort(as.numeric(SummarizedExperiment::assay(imputed)[, sample_col]))
  )
})

test_that("SomaScan RFU is still log2 transformed (linear scale)", {
  skip_if_not_installed("SomaDataIO")
  soma <- create_se_from_soma(SomaDataIO::example_data, filter = FALSE)
  expect_false(ProtPipe2::has_step(soma, "log2_transform"))
})

test_that("Olink objects are flagged log2 regardless of import path", {
  # The Shiny app does not call create_se_from_olink(); it pipes read_NPX()
  # through olink_all_output() into create_se() directly, so the flag has to
  # come from creation_method rather than from the wrapper.
  wide <- ProtPipe2::olink_all_output(npx)$data
  via_app <- ProtPipe2::create_se(
    dat = wide,
    intensity_cols = 5:ncol(wide),
    creation_method = "Olink"
  )
  expect_true(ProtPipe2::has_step(via_app, "log2_transform"))
  expect_length(S4Vectors::metadata(via_app)$processing_log, 1)

  via_wrapper <- create_se_from_olink(npx, meta, filter = FALSE)
  expect_true(ProtPipe2::has_step(via_wrapper, "log2_transform"))
  # the wrapper must not record the step a second time
  expect_length(S4Vectors::metadata(via_wrapper)$processing_log, 1)

  # non-Olink platforms are untouched
  for (m in c("SomaScan", "Standard Matrix", "Unknown")) {
    se <- ProtPipe2::create_se(dat = wide, intensity_cols = 5:ncol(wide), creation_method = m)
    expect_false(ProtPipe2::has_step(se, "log2_transform"))
  }
})
