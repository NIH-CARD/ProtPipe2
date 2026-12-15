test_that("display levels and labels preserve distinct features", {
  expect_identical(plot_group_levels(c("day_3", "day_0", "day_10")),
                   c("day_0", "day_3", "day_10"))
  expect_identical(plot_group_levels(factor(c("B", "A"), levels = c("A", "B", "C"))), c("A", "B"))
  expect_identical(plot_protein_labels(c("PPT2;PPT2;;", "PPT2", "A;B;A"), c("1", "2", "3")),
                   c("PPT2", "PPT2.1", "A;B"))
})

test_that("heatmap labels follow protein IDs and factor order", {
  m <- matrix(c(1, 8, 3, 2, 4, 1), nrow = 2,
              dimnames = list(c("z", "a"), c("s1", "s2", "s3")))
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(m), rowData = S4Vectors::DataFrame(Gene = c("Z;Z", "A")),
    colData = S4Vectors::DataFrame(Group = factor(c("day_10", "day_0", "day_3"),
      levels = c("day_0", "day_3", "day_10"))))
  p <- plot_proteomics_heatmap(se, protmeta_col = "Gene", condition = "Group")
  expect_identical(levels(p$data$Sample), c("day_0", "day_3", "day_10"))
  expect_equal(p$data$ZScore[p$data$Protein == "Z" & p$data$Sample == "day_10"],
               as.numeric(scale(m["z", ]))[1])
  expect_identical(SummarizedExperiment::assay(se), m)
  expect_identical(levels(plot_pg_counts(se, condition = "Group")$data$Condition),
                   c("day_0", "day_3", "day_10"))
})

test_that("heatmap works with automatic row names", {
  m <- matrix(c(1, 8, 3, 2, 4, 1), nrow = 2,
              dimnames = list(NULL, c("s1", "s2", "s3")))
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(m), rowData = S4Vectors::DataFrame(Gene = c("Z;Z", "A")))
  p <- plot_proteomics_heatmap(se)
  expect_equal(nrow(p$data), 6L)
  expect_setequal(as.character(p$data$Protein), c("Z", "A"))
  expect_equal(p$data$ZScore[p$data$Protein == "Z" & p$data$Sample == "s1"],
               as.numeric(scale(m[1, ]))[1])
})

test_that("natural ordering handles unpadded and padded timepoints", {
  expect_identical(plot_group_levels(c("Day0", "Day28", "Day03", "Day07", "Day10", "Day14", "Day21")),
    c("Day0", "Day03", "Day07", "Day10", "Day14", "Day21", "Day28"))
  expect_identical(natural_display_order(c("Day28_1", "Day03_10", "Day03_2")),
    c("Day03_2", "Day03_10", "Day28_1"))
  expect_identical(natural_display_order(character()), character())
})
