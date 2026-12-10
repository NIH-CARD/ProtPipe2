% Generated manually pending roxygen2 regeneration
\name{do_linear_model}
\alias{do_linear_model}
\alias{do_linear_model,SummarizedExperiment-method}
\title{Fit Covariate-adjusted Per-protein Linear Models}
\usage{
do_linear_model(object, predictor, covariates = NULL)
}
\arguments{
  \item{object}{A \code{SummarizedExperiment} object.}
  \item{predictor}{A numeric column name in \code{colData(object)} to test.}
  \item{covariates}{Optional character vector of additional sample metadata columns to adjust for.}
}
\value{A data frame containing feature annotations, limma model statistics,
\code{P.Value}, and Benjamini-Hochberg \code{adj.P.Val}.}
\description{Fits a limma linear model for every feature using a numeric predictor
and optional sample-level covariates. Missing assay values must be imputed first.}

\details{Applies \code{log2(x + 1)} unless the object is already marked as
log2 transformed. Missing assay values are rejected before metadata filtering.
Samples with missing predictor or covariate values are excluded. At least three
complete samples and a full-rank design with residual degrees of freedom are
required. The \code{logFC} column is the fitted change in log2 intensity per
one-unit increase in the predictor, holding covariates fixed.}

\examples{
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
SummarizedExperiment::colData(se)$Age <- c(20, 30, 40, 50)
do_linear_model(se, predictor = "Age")
}
