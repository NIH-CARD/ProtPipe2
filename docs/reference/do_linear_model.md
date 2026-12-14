# Fit Covariate-adjusted Per-protein Linear Models

Fits a limma linear model for every feature using a numeric predictor
and optional sample-level covariates. Missing assay values must be
imputed first.

## Usage

``` r
do_linear_model(object, predictor, covariates = NULL)
```

## Arguments

- object:

  A `SummarizedExperiment` object.

- predictor:

  A numeric column name in `colData(object)` to test.

- covariates:

  Optional character vector of additional sample metadata columns to
  adjust for.

## Value

A data frame containing feature annotations, limma model statistics,
`P.Value`, and Benjamini-Hochberg `adj.P.Val`.

## Details

Applies `log2(x + 1)` unless the object is already marked as log2
transformed. Missing assay values are rejected before metadata
filtering. Samples with missing predictor or covariate values are
excluded. At least three complete samples and a full-rank design with
residual degrees of freedom are required. The `logFC` column is the
fitted change in log2 intensity per one-unit increase in the predictor,
holding covariates fixed.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
SummarizedExperiment::colData(se)$Age <- c(20, 30, 40, 50)
do_linear_model(se, predictor = "Age")
#>   Protein       logFC  AveExpr         t     P.Value  adj.P.Val         B
#> 1      P1  0.04245151 4.049011  4.005874 0.007071522 0.02121457  1.117157
#> 2      P2 -0.01629464 4.335171 -1.485089 0.188060751 0.27754560 -5.721285
#> 3      P3  0.01464267 5.251309  1.193978 0.277545599 0.27754560 -6.106599
```
