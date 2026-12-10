test_that("Olink QC filtering excludes failed samples and preserves flagged values", {
  testthat::skip_if_not_installed("tidyr")
  toy <- data.frame(
    SampleID = rep(c("good", "bad"), each = 2),
    UniProt = rep(c("P1", "P2"), 2),
    Assay = rep(c("A1", "A2"), 2),
    OlinkID = rep(c("OID1", "OID2"), 2),
    NPX = c(1, 2, 3, 4),
    LOD = 0,
    QC_Warning = c("Pass", "Pass", "Warning", "Warning"),
    AssayFlag = c("FALSO", "VERO", "FALSO", "FALSO")
  )
  out <- ProtPipe2::olink_all_output(toy, filter = TRUE)
  expect_true("good" %in% names(out$data))
  expect_false("bad" %in% names(out$data))
  expect_equal(out$data$good[out$data$OlinkID == "OID2"], 2)
  expect_false(out$detection[out$data$OlinkID == "OID2", "good"])
})

test_that("platform detection and QC descriptions match the Shiny workflow", {
  csv_path <- tempfile(fileext = ".csv")
  on.exit(unlink(csv_path), add = TRUE)
  utils::write.csv(
    data.frame(SampleID = "S1", Assay = "A1", NPX = 2, OlinkID = "OID1"),
    csv_path,
    row.names = FALSE
  )

  expect_identical(ProtPipe2::detect_proteomics_platform(csv_path), "Olink")
  expect_identical(
    ProtPipe2::platform_qc_description("Standard Matrix"),
    "Processed MS / standard-matrix QC: each finite, non-missing abundance is considered detected. QC summaries do not change the uploaded values."
  )
  expect_error(ProtPipe2::platform_qc_description("Unknown"), "must be one of")
})

test_that("create_se supports character and numeric intensity columns", {
  
  dat <- data.frame(
    Protein = c("P1", "P2"),
    NumericAnnotation = c(100, 200),
    S1 = c(10, 20),
    S2 = c(30, 40)
  )
  
  meta <- data.frame(
    SampleID = c("S1", "S2"),
    group = c("A", "B")
  )
  
  se_names <- ProtPipe2::create_se(
    dat, meta,
    intensity_cols = c("S1", "S2")
  )
  
  se_indices <- ProtPipe2::create_se(
    dat, meta,
    intensity_cols = c(3L, 4L)
  )
  
  expect_equal(
    SummarizedExperiment::assay(se_names),
    SummarizedExperiment::assay(se_indices)
  )
  
  expect_identical(
    colnames(se_names),
    c("S1", "S2")
  )
  
  expect_true(
    "NumericAnnotation" %in%
      names(SummarizedExperiment::rowData(se_names))
  )
  
  expect_true(methods::validObject(se_names))
})


test_that("create_se preserves single-sample dimensions", {
  
  dat <- data.frame(
    Protein = c("P1", "P2"),
    S1 = c(10, 20)
  )
  
  meta <- data.frame(SampleID = "S1")
  
  se <- ProtPipe2::create_se(
    dat, meta,
    intensity_cols = "S1"
  )
  
  expect_equal(dim(se), c(2L, 1L))
  expect_identical(colnames(se), "S1")
  
  expect_equal(
    as.numeric(SummarizedExperiment::assay(se)),
    c(10, 20)
  )
  
  expect_true(methods::validObject(se))
})


test_that("create_se rejects invalid intensity selections", {
  
  dat <- data.frame(
    Protein = c("P1", "P2"),
    S1 = c(10, 20)
  )
  
  expect_error(
    ProtPipe2::create_se(dat, intensity_cols = "Missing"),
    "Unknown intensity columns"
  )
  
  expect_error(
    ProtPipe2::create_se(dat, intensity_cols = 3),
    "Invalid intensity column indices"
  )
  
  expect_error(
    ProtPipe2::create_se(dat, intensity_cols = c(2, 2)),
    "Duplicate intensity columns"
  )
  
  expect_error(
    ProtPipe2::create_se(dat, intensity_cols = "Protein"),
    "Non-numeric intensity columns"
  )
})


test_that("create_se rejects ambiguous sample identifiers", {
  
  dat <- data.frame(
    Protein = c("P1", "P2"),
    S1 = c(10, 20),
    S2 = c(30, 40)
  )
  
  names(dat)[2:3] <- c("Sample A", "Sample.A")
  
  expect_error(
    ProtPipe2::create_se(
      dat,
      intensity_cols = 2:3
    ),
    "Sample IDs become duplicated"
  )
  
  names(dat)[2:3] <- c("S1", "S2")
  
  meta <- data.frame(
    SampleID = c("S1", NA_character_)
  )
  
  expect_error(
    ProtPipe2::create_se(dat, meta, 2:3),
    "missing or empty"
  )
})


test_that("log2 transformation rejects invalid linear intensities", {
  
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(
      intensities = matrix(c(-1, 10), ncol = 1)
    )
  )
  
  expect_error(
    ProtPipe2::log2_transform(se),
    "non-negative"
  )
  
  SummarizedExperiment::assay(se)[1, 1] <- Inf
  
  expect_error(
    ProtPipe2::log2_transform(se),
    "infinite"
  )
})


test_that("log2 transformation is not applied twice", {
  
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(
      intensities = matrix(c(0, 3, 15), ncol = 1)
    )
  )
  
  first <- ProtPipe2::log2_transform(se)
  second <- ProtPipe2::log2_transform(first)
  
  expect_identical(first, second)
  
  expect_equal(
    as.numeric(SummarizedExperiment::assay(second)),
    c(0, 2, 4)
  )
})


test_that("Olink NPX values are not log2 transformed again", {
  
  dat <- data.frame(
    Protein = c("P1", "P2"),
    S1 = c(-2, 3),
    S2 = c(-1, 4)
  )
  
  se <- ProtPipe2::create_se(
    dat,
    intensity_cols = 2:3,
    creation_method = "Olink"
  )
  
  expect_true(
    ProtPipe2::has_step(se, "log2_transform")
  )
  
  expect_identical(
    ProtPipe2::log2_transform(se),
    se
  )
})
test_that("Olink missing measurements remain missing", {
  npx <- data.frame(SampleID = c("S1", "S1", "S2"),
    UniProt = "P1", Assay = "G1", OlinkID = "OID1",
    NPX = c(NA_real_, NA_real_, 3), LOD = NA_real_, QC_Warning = "PASS")
  out <- ProtPipe2::olink_all_output(npx)
  expect_identical(out$data$LOD, NA_real_)
  expect_identical(out$data$S1, NA_real_)
  expect_equal(out$data$S2, 3)
  expect_false(any(out$detection))
})

test_that("Olink detection aligns by complete feature key and sample", {
  npx <- data.frame(SampleID = c("S2", "S1", "S1", "S2"),
    UniProt = c("P2", "P1", "P2", "P1"),
    Assay = c("G2", "G1", "G2", "G1"), OlinkID = "OID1",
    NPX = c(1, 5, 6, 2), LOD = 3, QC_Warning = "PASS")
  out <- ProtPipe2::olink_all_output(npx)
  cols <- c("S1", "S2")
  expect_equal(unname(out$detection[, cols, drop = FALSE]),
               unname(as.matrix(out$data[, cols, drop = FALSE]) >= 3))
  expect_equal(dim(out$detection), c(2L, 2L))
  npx$QC_Warning <- "WARN"
  expect_error(ProtPipe2::olink_all_output(npx), "No Olink measurements remain")
})

test_that("Olink QC synchronizes known excluded metadata", {
  npx <- data.frame(SampleID = c("S1", "S2"), UniProt = "P1",
    Assay = "G1", OlinkID = "OID1", NPX = c(5, 6), LOD = 3,
    QC_Warning = c("PASS", "WARN"))
  meta <- data.frame(SampleID = c("S1", "S2"), Group = c("A", "B"))
  expect_no_warning(se <- ProtPipe2::create_se_from_olink(npx, meta))
  expect_identical(colnames(se), "S1")
  expect_equal(as.numeric(SummarizedExperiment::assay(se)), 5)
})

test_that("platform detection rejects unsupported and empty files", {
  path <- tempfile(fileext = ".pdf")
  empty <- tempfile(fileext = ".csv")
  on.exit(unlink(c(path, empty)))
  file.create(path, empty)
  expect_error(ProtPipe2::detect_proteomics_platform(path), "Unsupported file extension")
  expect_error(suppressWarnings(ProtPipe2::detect_proteomics_platform(empty)),
               "Unable to read|contains no data")
})

test_that("platform detection supports tab-delimited text", {
  path <- tempfile(fileext = ".txt")
  on.exit(unlink(path))
  utils::write.table(data.frame(SampleID = "S1", Assay = "G1",
    OlinkID = "OID1", NPX = 5), path, sep = "\t", row.names = FALSE, quote = FALSE)
  expect_identical(ProtPipe2::detect_proteomics_platform(path), "Olink")
})

test_that("SomaScan rejects duplicate external metadata IDs", {
  skip_if_not_installed("SomaDataIO")
  expect_error(ProtPipe2::create_se_from_soma(SomaDataIO::example_data,
    data.frame(SampleID = c("S1", "S1"))), "duplicate SampleID")
})
