test_that("volcano preserves global options and handles zero p-values", {
  d <- data.frame(Gene=c("A","B","C"), logFC=c(2,-2,0),
                  adj.P.Val=c(0,0.001,1), imputation_dependent=c(TRUE,FALSE,NA))
  old <- getOption("ggrepel.max.overlaps")
  p <- ProtPipe2::plot_volcano(d, label_col="Gene")
  expect_identical(getOption("ggrepel.max.overlaps"), old)
  expect_true(all(is.finite(ggplot2::ggplot_build(p)$data[[1]]$y)))
  expect_match(p$labels$caption, "entirely imputed")
  expect_error(ProtPipe2::plot_volcano(transform(d, adj.P.Val=2)), "P-values")
})
