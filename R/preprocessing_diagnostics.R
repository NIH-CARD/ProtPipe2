#' Compare Imputed and Observed Abundance Distributions
#' @param object An imputed SummarizedExperiment with protpipe_missing_mask.
#' @param before Optional matched pre-imputation SummarizedExperiment. Supply
#'   it for a direct comparison, especially after subsequent transformations.
#' @return A list with an overlay histogram (plot), before_plot, after_plot,
#'   sample_plot and per-sample counts (including imputed_fraction).
#' @details Uses the current primary assay and original missingness mask.
#' Observed and filled values are shown separately; run immediately after
#' imputation, before subsequent transformations. Counts include unresolved NA.
#' Histograms show counts, not probability densities.
#' @export
#' @examples
#' se <- SummarizedExperiment::SummarizedExperiment(
#'   assays=list(matrix(c(1,2,NA,4),2)))
#' plot_imputation_distribution(impute(se, 0))$plot
plot_imputation_distribution <- function(object, before = NULL) {
  m <- as.matrix(SummarizedExperiment::assay(object))
  mask <- SummarizedExperiment::assays(object)[["protpipe_missing_mask"]]
  if (is.null(mask) || !is.logical(mask) || anyNA(mask)) stop("A valid original missingness mask is required.")
  mask <- as.matrix(mask)
  ids <- colnames(object)
  if (is.null(ids)) ids <- as.character(seq_len(ncol(m)))
  ok <- is.finite(m)
  d <- data.frame(value=c(m[ok & !mask],m[ok & mask]),
                  source=rep(c("Observed","Imputed"),c(sum(ok & !mask),sum(ok & mask))))
  counts <- data.frame(sample=ids, observed=colSums(ok & !mask),
                       imputed=colSums(ok & mask), unresolved=colSums(!ok))
  counts$imputed_fraction <- counts$imputed / nrow(m)
  original <- m[ok & !mask]
  if (!is.null(before)) {
    if (!methods::is(before, "SummarizedExperiment") ||
        !identical(dim(before), dim(object)) ||
        !identical(dimnames(before), dimnames(object))) {
      stop("Before and after objects must have matching dimensions and identifiers.")
    }
    original_matrix <- as.matrix(SummarizedExperiment::assay(before))
    if (!identical(unname(is.na(original_matrix)), unname(mask))) {
      stop("Before object does not match the original missingness mask.")
    }
    original <- original_matrix[is.finite(original_matrix)]
  }
  if (!length(original) || !nrow(d)) stop("No finite intensities to plot.")
  limits <- range(c(original, d$value))
  if (diff(limits) == 0) limits <- limits + c(-0.5, 0.5)
  breaks <- seq(limits[1], limits[2], length.out = 51L)
  histogram <- function(df, title) {
    ggplot2::ggplot(df, ggplot2::aes(x=.data$value, fill=.data$source)) +
      ggplot2::geom_histogram(breaks=breaks, position="identity", alpha=.5) +
      ggplot2::scale_fill_manual(values=c(Observed="#4477AA", Imputed="#EE7733")) +
      ggplot2::labs(title=title, x="Abundance (current scale)", y="Count", fill=NULL) +
      ggplot2::theme_minimal()
  }
  after_plot <- histogram(d, "After imputation (current assay)")
  before_plot <- histogram(data.frame(value=original, source="Observed"),
    if (is.null(before)) "Observed values in current assay" else "Before imputation")
  sample_plot <- ggplot2::ggplot(counts, ggplot2::aes(x=.data$sample, y=100*.data$imputed_fraction)) +
    ggplot2::geom_col() + ggplot2::coord_flip() +
    ggplot2::labs(x="Sample", y="Imputed values (% of features)") + ggplot2::theme_minimal()
  list(plot=after_plot, counts=counts, before_plot=before_plot,
       after_plot=after_plot, sample_plot=sample_plot)
}

#' Compare PCA Before and After Batch Correction
#' @param before,after Matched SummarizedExperiment objects, with finite primary assays.
#' @param batch Column name of the batch variable.
#' @param condition Column name of the biological condition.
#' @return A list of two ggplot objects and their PCA results.
#' @details Separate standardized PCAs use the same features with nonzero variance
#' in both objects. Axes may rotate and explained variance may differ. This is
#' exploratory QC, not evidence that biological effects have been preserved.
#' @export
#' @examples
#' m <- matrix(c(1,3,2,4,5,2,4,7,8,6,9,5),3)
#' colnames(m) <- paste0("S",1:4)
#' se <- SummarizedExperiment::SummarizedExperiment(assays=list(m),
#'   colData=S4Vectors::DataFrame(Batch=c("A","A","B","B"),Group=c("X","Y","X","Y")))
#' compare_batch_pca(se,se,"Batch","Group")$before
compare_batch_pca <- function(before, after, batch, condition) {
  if (!identical(dim(before),dim(after)) || !identical(dimnames(before),dimnames(after))) stop("Objects must have identical feature and sample order.")
  d <- as.data.frame(SummarizedExperiment::colData(before))
  e <- as.data.frame(SummarizedExperiment::colData(after))
  vars <- c(batch,condition)
  if (!all(vars %in% names(d)) || !all(vars %in% names(e)) || !identical(d[,vars,drop=FALSE],e[,vars,drop=FALSE])) stop("Matching batch and condition metadata are required.")
  x <- as.matrix(SummarizedExperiment::assay(before)); y <- as.matrix(SummarizedExperiment::assay(after))
  if (ncol(x)<2L || any(!is.finite(x)) || any(!is.finite(y))) stop("PCA requires finite assays and at least two samples.")
  keep <- apply(x,1,stats::var)>1e-9 & apply(y,1,stats::var)>1e-9
  if (sum(keep)<2L) stop("Not enough shared variable features.")
  make <- function(m,title) {
    p <- stats::prcomp(t(m[keep,,drop=FALSE]),scale.=TRUE)
    df <- data.frame(PC1=p$x[,1],PC2=p$x[,2],Batch=factor(d[[batch]]),Condition=factor(d[[condition]]))
    pct <- 100*p$sdev^2/sum(p$sdev^2)
    list(plot=ggplot2::ggplot(df,ggplot2::aes(x=.data$PC1,y=.data$PC2,color=.data$Condition,shape=.data$Batch)) + ggplot2::geom_point() + ggplot2::labs(title=title,x=sprintf("PC1 (%.1f%%)",pct[1]),y=sprintf("PC2 (%.1f%%)",pct[2])) + ggplot2::theme_minimal(), pca=p)
  }
  a <- make(x,"Before correction"); b <- make(y,"After correction")
  list(before=a$plot,after=b$plot,pca_before=a$pca,pca_after=b$pca)
}
