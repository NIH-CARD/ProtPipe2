test_that("PCA helpers return structured output on imputed data", {
  se <- load_basic_imputed_se()

  pcs <- ProtPipe2::get_PCs(se, condition = "base_condition")

  expect_named(pcs, c("summary", "components"))
  expect_true(all(c("PC1", "PC2", "Sample", "Condition") %in% names(pcs$components)))

  p <- ProtPipe2::plot_PCs(se, condition = "base_condition", pc_x = "PC1", pc_y = "PC2")
  expect_s3_class(p, "ggplot")
})

test_that("PCA retains components beyond PC5 for custom plotting", {
  set.seed(1)
  values <- matrix(rnorm(12 * 8), nrow = 12,
                   dimnames = list(paste0("P", 1:12), paste0("S", 1:8)))
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(values))
  SummarizedExperiment::colData(se)$group <- rep(c("A", "B"), each = 4)
  pcs <- ProtPipe2::get_PCs(se, condition = "group")

  expect_true("PC7" %in% names(pcs$components))
  expect_s3_class(
    ProtPipe2::plot_PCs(se, condition = "group", pc_x = "PC3", pc_y = "PC7"),
    "ggplot"
  )
})

test_that("hierarchical clustering requires imputed data", {
  expect_error(
    ProtPipe2::plot_hierarchical_cluster(
      load_basic_se(),
      dist_method = "euclidean",
      hclust_method = "complete"
    )
  )

  p <- ProtPipe2::plot_hierarchical_cluster(
    load_basic_imputed_se(),
    dist_method = "euclidean",
    hclust_method = "complete"
  )
  expect_s3_class(p, "ggplot")
})

test_that("UMAP helpers return structured output on imputed data", {
  skip_if_not_installed("umap")

  set.seed(1)
  se <- load_basic_imputed_se()
  umap_df <- ProtPipe2::get_umap(se, condition = "base_condition", neighbors = 5)

  expect_true(all(c("Sample", "UMAP1", "UMAP2", "Condition") %in% names(umap_df)))

  set.seed(1)
  p <- ProtPipe2::plot_umap(se, condition = "base_condition", neighbors = 5)
  expect_s3_class(p, "ggplot")
})

test_that("PCA and clustering reject degenerate inputs", {
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(matrix(c(1, 2, 3, 3), 2, byrow = TRUE)))
  expect_error(ProtPipe2::get_PCs(se, condition = NA), "Not enough features")
  expect_error(ProtPipe2::get_PCs(se[, 1], condition = NA), "two samples")
  expect_error(ProtPipe2::plot_hierarchical_cluster(se[, 1], dist_method = "euclidean", hclust_method = "complete"), "two samples")
})

test_that("UMAP explicit seed is reproducible and restores RNG state", {
  skip_if_not_installed("umap")
  m <- outer(seq_len(12),seq_len(10),function(i,j) sin(i*j)+cos(i+j))
  dimnames(m) <- list(paste0("P",1:12),paste0("S",1:10))
  se <- SummarizedExperiment::SummarizedExperiment(assays=list(m))
  had_seed <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
  if (had_seed) prior <- get(".Random.seed", envir=.GlobalEnv)
  on.exit(if (had_seed) assign(".Random.seed",prior,envir=.GlobalEnv) else if (exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
  set.seed(123)
  old <- .Random.seed
  a <- ProtPipe2::get_umap(se,neighbors=3,seed=42)
  expect_identical(.Random.seed,old)
  b <- ProtPipe2::get_umap(se,neighbors=3,seed=42)
  expect_equal(a,b,tolerance=1e-8)
  expect_identical(.Random.seed,old)
  expect_error(ProtPipe2::get_umap(se,neighbors=3,seed=1.5),"integer")
  expect_error(ProtPipe2::get_umap(se,neighbors=3,seed=Inf),"integer")
  expect_error(ProtPipe2::get_umap(se,neighbors=3,n_epochs=10),"Additional")
  expect_error(ProtPipe2::get_umap(se[,1:2],neighbors=2),"neighbors")
})
