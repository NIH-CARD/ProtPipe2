#' Diagnose Batch and Covariate Associations Before Correction
#'
#' Screens sample metadata for potential confounding without changing the assay.
#' @param object A SummarizedExperiment.
#' @param batch Character vector of categorical batch column names.
#' @param covariates Character vector of biological or clinical column names.
#'   Numeric columns are continuous; encode categorical numeric codes as factors.
#' @details Categorical associations use uncorrected Cramer's V, sqrt(chi-square /
#'   (n * min(r-1,c-1))). Continuous associations use the correlation ratio,
#'   sqrt(between-group sum of squares / total sum of squares). Both range from
#'   zero to one but are not directly equivalent. Pairwise complete observations
#'   are used; constant variables return NA. Sparse tables and many batch levels
#'   can inflate associations. The additive design uses complete cases across all
#'   requested variables. Rank deficiency indicates non-identifiable coefficients;
#'   full rank does not guarantee precise estimates or absence of confounding.
#' @return A list containing association_table, heatmap, count_tables,
#'   count_heatmaps, composition_plots and design_diagnostics. No assay is modified.
#'   The condition number is the ratio of extreme singular values of centered,
#'   scaled non-intercept design columns; large values indicate possible near
#'   collinearity, not a universal rejection threshold. Composition plots show
#'   within-batch proportions among pairwise complete samples.
#' @export
#' @examples
#' se <- SummarizedExperiment::SummarizedExperiment(
#'   assays = list(matrix(1:12, 3)),
#'   colData = S4Vectors::DataFrame(Batch = c('A','A','B','B'),
#'                                Disease = c('X','Y','X','Y')))
#' diagnose_batch(se, 'Batch', 'Disease')$association_table
diagnose_batch <- function(object, batch, covariates) {
  if (!methods::is(object, "SummarizedExperiment")) stop("Expected a SummarizedExperiment.")
  d <- as.data.frame(SummarizedExperiment::colData(object))
  vars <- c(batch, covariates)
  if (!is.character(batch) || !is.character(covariates) || !length(batch) ||
      !length(covariates) || anyNA(vars) || anyDuplicated(vars) || !all(vars %in% names(d))) {
    stop("Specify distinct existing batch and covariate columns.", call. = FALSE)
  }
  d <- d[, vars, drop = FALSE]
  for (v in vars) {
    x <- d[[v]]
    if (v %in% batch || is.factor(x) || is.character(x) || is.logical(x)) {
      x <- as.character(x); x[!is.na(x) & !nzchar(trimws(x))] <- NA_character_
      d[[v]] <- factor(x)
    } else if (is.numeric(x)) {
      x[!is.finite(x)] <- NA_real_; d[[v]] <- x
    } else stop("Unsupported covariate type: ", v)
  }
  rows <- list(); tables <- list(); plots <- list(); composition <- list()
  for (b in batch) for (v in covariates) {
    ok <- stats::complete.cases(d[, c(b,v), drop = FALSE]); n <- sum(ok)
    g <- droplevels(d[[b]][ok]); x <- d[[v]][ok]; val <- NA_real_
    if (is.factor(x)) {
      tab <- table(g, droplevels(x)); method <- "Cramer's V"
      if (nrow(tab)>1L && ncol(tab)>1L) {
        expected <- outer(rowSums(tab), colSums(tab))/n
        val <- sqrt(sum((tab-expected)^2/expected)/(n*min(dim(tab)-1L)))
      }
      key <- paste(b,v,sep=" / "); tables[[key]] <- tab
      td <- as.data.frame(tab); names(td) <- c("Batch", "Covariate", "Count")
      plots[[key]] <- ggplot2::ggplot(td, ggplot2::aes(x=.data$Covariate,y=.data$Batch,fill=.data$Count)) +
        ggplot2::geom_tile() + ggplot2::geom_text(ggplot2::aes(label=.data$Count)) +
        ggplot2::labs(x=v,y=b,title=key) + ggplot2::theme_minimal()
      composition[[key]] <- ggplot2::ggplot(td, ggplot2::aes(x=.data$Batch,y=.data$Count,fill=.data$Covariate)) +
        ggplot2::geom_col(position="fill") + ggplot2::labs(x=b,y="Proportion",fill=v,title=key) + ggplot2::theme_minimal()
    } else {
      method <- "Correlation ratio (eta)"
      if (nlevels(g)>1L && n>1L && stats::var(x)>0) {
        val <- sqrt(sum((stats::ave(x,g,FUN=mean)-mean(x))^2)/sum((x-mean(x))^2))
      }
    }
    rows[[length(rows)+1L]] <- data.frame(batch=b,covariate=v,method=method,
      association=min(1,val),n=n,n_missing=nrow(d)-n)
  }
  a <- do.call(rbind,rows)
  a$label <- ifelse(is.na(a$association),"NA",sprintf("%.2f",a$association))
  heat <- ggplot2::ggplot(a,ggplot2::aes(x=.data$batch,y=.data$covariate,fill=.data$association)) +
    ggplot2::geom_tile(color="white") + ggplot2::geom_text(ggplot2::aes(label=.data$label)) +
    ggplot2::scale_fill_gradient(low="white",high="#D65B50",limits=c(0,1),na.value="grey80") +
    ggplot2::labs(title="Batch-covariate association before correction",x="Batch",y="Covariate",fill="Association",caption="Cramer's V (categorical); eta (continuous). Not a test of estimability.") + ggplot2::theme_minimal()
  complete <- stats::complete.cases(d); dc <- droplevels(d[complete,,drop=FALSE])
  design <- tryCatch(stats::model.matrix(~ .,dc),error=function(e) NULL)
  rank <- if (is.null(design) || !nrow(design)) NA_integer_ else qr(design)$rank
  full <- if (is.na(rank)) NA else rank == ncol(design)
  condition_number <- NA_real_
  if (!is.null(design) && nrow(design)>1L && ncol(design)>1L) {
    z <- design[, -1L, drop=FALSE]
    if (all(apply(z,2,stats::sd)>0)) {
      singular <- svd(scale(z), nu=0, nv=0)$d
      condition_number <- if (!isTRUE(full)) Inf else max(singular)/min(singular)
    }
  }
  list(composition_plots=composition, association_table=a,heatmap=heat,count_tables=tables,count_heatmaps=plots,
       design_diagnostics=list(design_matrix=design,rank=rank,full_rank=full,
         condition_number=condition_number, n_complete=sum(complete),n_excluded=sum(!complete),
         residual_df=if(is.na(rank)) NA_integer_ else nrow(design)-rank,
         recommendation=if(is.na(full)) "Design could not be assessed" else if(!full) "Do not correct: rank-deficient design" else "Design is full rank; assess imbalance and precision before correction"))
}
