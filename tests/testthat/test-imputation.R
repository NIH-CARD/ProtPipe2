test_that("imputation rejects invalid numeric inputs", {
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(matrix(c(1, NA, 3, 4), 2)))
  expect_error(ProtPipe2::impute(se, Inf))
  expect_error(ProtPipe2::impute_min(se, alpha = NA_real_))
  expect_error(ProtPipe2::impute_left_dist(se, seed = 1.5), "integer")
  expect_error(ProtPipe2::impute_left_dist(se, shift = Inf))
})

test_that("sample-wise imputation preserves observed values and original mask", {
  m <- rbind(c(25, NA, 25), c(20, 18, 20), c(22, 22, 22), c(NA, NA, NA))
  se <- SummarizedExperiment::SummarizedExperiment(assays=list(m))
  out <- ProtPipe2::impute_left_dist(se, method="sample", scale=0)
  x <- SummarizedExperiment::assay(out)
  expect_equal(x[1,2], mean(log2(c(18,22)+1)) - 1.8 * stats::sd(log2(c(18,22)+1)))
  expect_equal(x[!is.na(m)], log2(m[!is.na(m)]+1))
  expect_true(all(is.na(x[4,])))
  expect_equal(SummarizedExperiment::assays(out)[["protpipe_missing_mask"]], is.na(m))
  expect_equal(SummarizedExperiment::assay(ProtPipe2::impute_left_dist(se, method="sample", seed=7)),
               SummarizedExperiment::assay(ProtPipe2::impute_left_dist(se, method="sample", seed=7)))
  expect_true(all(is.na(SummarizedExperiment::assay(ProtPipe2::impute_mean(se))[4,])))
  expect_true(all(is.na(SummarizedExperiment::assay(ProtPipe2::impute_min(se))[4,])))
  expect_true(all(is.na(SummarizedExperiment::assay(ProtPipe2::impute_median(se))[4,])))
})
test_that("protein-wise imputation does not invent a distribution from one value", {
  se <- SummarizedExperiment::SummarizedExperiment(assays=list(matrix(c(25,NA,NA),1)))
  expect_equal(SummarizedExperiment::assay(ProtPipe2::impute_left_dist(se, method="protein")), SummarizedExperiment::assay(ProtPipe2::log2_transform(se)))
})

test_that("imputation diagnostics and subsetting retain original missingness", {
  m <- matrix(c(1,NA,3,4,5,6),2)
  se <- SummarizedExperiment::SummarizedExperiment(assays=list(m))
  out <- ProtPipe2::impute(se,0)
  qc <- ProtPipe2::plot_imputation_distribution(out)
  expect_equal(sum(qc$counts$imputed),1)
  expect_s3_class(qc$plot,"ggplot")
  expect_equal(SummarizedExperiment::assays(out[,1])[['protpipe_missing_mask']],is.na(m[,1,drop=FALSE]))
  expect_equal(SummarizedExperiment::assay(out),replace(m,is.na(m),0))
})

test_that("feature imputation agrees with independent calculations", {
  m <- rbind(c(10,NA,20,40),c(5,7,NA,9))
  se <- SummarizedExperiment::SummarizedExperiment(assays=list(m))
  a <- function(x) SummarizedExperiment::assay(x)
  expect_equal(a(ProtPipe2::impute_mean(se))[1,2],70/3)
  expect_equal(a(ProtPipe2::impute_median(se))[1,2],20)
  expect_equal(a(ProtPipe2::impute_min(se,alpha=.5))[1,2],5)
  expect_equal(a(ProtPipe2::impute_left_dist(se,scale=0,method="protein"))[1,2],
    mean(log2(c(10,20,40)+1))-1.8*stats::sd(log2(c(10,20,40)+1)))
  log_se <- ProtPipe2::log2_transform(se)
  observed <- log2(c(10,20,40)+1)
  expect_equal(a(ProtPipe2::impute_left_dist(log_se,shift=4,scale=0,method="protein"))[1,2],
    mean(observed)-4*stats::sd(observed))
  out <- ProtPipe2::impute_mean(se)
  qc <- ProtPipe2::plot_imputation_distribution(out,before=se)
  expect_s3_class(qc$before_plot,"ggplot")
  expect_s3_class(qc$after_plot,"ggplot")
  expect_s3_class(qc$sample_plot,"ggplot")
  expect_equal(qc$counts$imputed_fraction,c(0,.5,.5,0))
  expect_error(ProtPipe2::plot_imputation_distribution(out,before=out),"mask")
})


test_that("left-shift defaults to sample-wise imputation", {
  m <- rbind(c(25, NA, 25), c(20, 18, 20), c(22, 22, 22))
  se <- SummarizedExperiment::SummarizedExperiment(assays=list(m))
  out <- ProtPipe2::impute_left_dist(se, scale=0)
  explicit <- ProtPipe2::impute_left_dist(se, scale=0, method="sample")
  expect_identical(formals(ProtPipe2::impute_left_dist)$method, "sample")
  expect_identical(SummarizedExperiment::assay(out), SummarizedExperiment::assay(explicit))
  expect_equal(SummarizedExperiment::assay(out)[1,2], mean(log2(c(18,22)+1)) - 1.8 * stats::sd(log2(c(18,22)+1)))
  log <- S4Vectors::metadata(out)$processing_log
  expect_identical(log[[length(log)]]$parameters$method, "sample")
})


test_that("local seed matches base R and restores caller state", {
  withr::with_seed(123, {
    before <- .Random.seed
    expected <- withr::with_seed(17, stats::rnorm(10))
    actual <- ProtPipe2:::with_protpipe_seed(17, stats::rnorm(10))
    expect_identical(actual, expected)
    expect_identical(.Random.seed, before)
    expect_error(ProtPipe2:::with_protpipe_seed(17, stop("test error")),
                 "test error")
    expect_identical(.Random.seed, before)
  })
})
test_that("automatic log2 agrees with explicit transformation", {
    m <- rbind(c(100, NA, 400), c(20, 80, 200), c(50, 60, 70))
    se <- SummarizedExperiment::SummarizedExperiment(assays = list(m))
    logged <- ProtPipe2::log2_transform(se)
    for (method in c("sample", "protein")) {
        expect_message(auto <- ProtPipe2::impute_left_dist(se, method = method),
                       "assuming linear intensities")
        explicit <- ProtPipe2::impute_left_dist(logged, method = method)
        expect_identical(SummarizedExperiment::assay(auto),
                         SummarizedExperiment::assay(explicit))
        expect_true(ProtPipe2::has_step(auto, "log2_transform"))
        expect_identical(SummarizedExperiment::assays(auto)[["protpipe_missing_mask"]],
                         is.na(m))
    }
})
