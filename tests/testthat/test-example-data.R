test_that("protpipe_example_se loads as a SummarizedExperiment", {
  data("protpipe_example_se", package = "ProtPipe2")

  expect_s4_class(protpipe_example_se, "SummarizedExperiment")
  expect_true("differentiation_day" %in% colnames(as.data.frame(SummarizedExperiment::colData(protpipe_example_se))))
  expect_equal(colnames(as.data.frame(SummarizedExperiment::colData(protpipe_example_se))), "differentiation_day")
})

test_that("bundled neuron differentiation tables load with expected structure", {
  data("neuron_differentiation_intensities", package = "ProtPipe2")
  data("neuron_differentiation_metadata", package = "ProtPipe2")
  data("ipsc_stem_cell_genes", package = "ProtPipe2")

  expect_s3_class(neuron_differentiation_intensities, "data.frame")
  expect_s3_class(neuron_differentiation_metadata, "data.frame")
  expect_s3_class(ipsc_stem_cell_genes, "data.frame")

  expect_true(all(c("PG.ProteinGroups", "PG.Genes") %in% colnames(neuron_differentiation_intensities)))
  expect_identical(colnames(neuron_differentiation_metadata), c("SampleID", "differentiation_day"))
  expect_true(is.ordered(neuron_differentiation_metadata$differentiation_day))
  expect_identical(
    levels(neuron_differentiation_metadata$differentiation_day),
    c("day_0", "day_3", "day_7", "day_10", "day_14", "day_21", "day_28")
  )
  expect_identical(colnames(ipsc_stem_cell_genes), "Gene")
})

test_that("bundled neuron differentiation tables reconstruct a SummarizedExperiment", {
  data("neuron_differentiation_intensities", package = "ProtPipe2")
  data("neuron_differentiation_metadata", package = "ProtPipe2")

  se <- ProtPipe2::create_se(
    data = neuron_differentiation_intensities,
    sample_metadata = neuron_differentiation_metadata,
    creation_method = "bundled neuron differentiation example"
  )

  expect_s4_class(se, "SummarizedExperiment")
  expect_true("differentiation_day" %in% colnames(as.data.frame(SummarizedExperiment::colData(se))))
  expect_equal(ncol(SummarizedExperiment::assay(se)), nrow(neuron_differentiation_metadata))
})

test_that("create_se documents and synchronizes numeric-leading sample IDs", {
  dat <- data.frame(Protein = c("P1", "P2"), check.names = FALSE)
  dat[["58"]] <- c(1, 2)
  dat[["301"]] <- c(3, 4)
  meta <- data.frame(SampleID = c("58", "301"), group = c("A", "B"))

  se <- ProtPipe2::create_se(dat, sample_metadata = meta, intensity_cols = 2:3)
  expect_identical(colnames(se), c("X58", "X301"))
  expect_identical(rownames(SummarizedExperiment::colData(se)), c("X58", "X301"))
})

test_that("create_se rejects duplicate metadata IDs and aligns mismatches", {
  dat <- data.frame(Protein = c("P1", "P2"), S1 = 1:2, S2 = 3:4)
  duplicates <- data.frame(SampleID = c("S1", "S1"), group = c("A", "B"))
  expect_error(ProtPipe2::create_se(dat, duplicates, 2:3), "duplicate")

  partial <- data.frame(SampleID = c("S1", "extra"), group = c("A", "B"))
  expect_warning(
    expect_warning(se <- ProtPipe2::create_se(dat, partial, 2:3),
                   "SampleIDs in metadata do not perfectly match"),
    "Dropped metadata rows"
  )
  expect_identical(rownames(SummarizedExperiment::colData(se)), c("S1", "S2"))
  expect_equal(as.character(SummarizedExperiment::colData(se)$group), c("A", NA_character_))
})
