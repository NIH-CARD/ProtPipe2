# Impute Missing Values with K Nearest Neighbors

Uses
[`impute::impute.knn()`](https://rdrr.io/pkg/impute/man/impute.knn.html)
to estimate genuinely missing values from similar feature profiles. The
input assay is arranged as features by samples.

## Usage

``` r
impute_knn(object, k = 10, rowmax = 0.5, colmax = 0.8, maxp = 1500, seed = 666)
```

## Arguments

- object:

  A `SummarizedExperiment` with a numeric primary assay.

- k:

  Number of neighboring feature profiles. Defaults to 10.

- rowmax:

  Maximum proportion of missing values allowed in a feature.

- colmax:

  Maximum proportion of missing values allowed in a sample.

- maxp:

  Maximum number of features in a recursive block.

- seed:

  Random seed recorded in the processing history. Defaults to 666.

## Value

A `SummarizedExperiment` with missing values imputed.

## Examples

``` r
if (requireNamespace("impute", quietly = TRUE)) {
  m <- matrix(as.numeric(seq_len(60)), nrow = 10)
  m[cbind(seq_len(3), seq_len(3))] <- NA_real_
  dat <- data.frame(Protein = paste0("P", seq_len(nrow(m))), m)
  names(dat)[-1] <- paste0("S", seq_len(ncol(m)))
  se <- create_se(dat, intensity_cols = seq.int(2, 7))
  impute_knn(se, k = 3, rowmax = 1, colmax = 1, seed = 17)
}
#> `sample_metadata` not provided. Generating a basic version from column names.
#> class: SummarizedExperiment 
#> dim: 10 6 
#> metadata(2): creation_method processing_log
#> assays(2): intensities protpipe_missing_mask
#> rownames: NULL
#> rowData names(1): Protein
#> colnames(6): S1 S2 ... S5 S6
#> colData names(1): base_condition
```
