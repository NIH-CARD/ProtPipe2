# Impute Missing Values with Random Forests

Uses
[`missForest::missForest()`](https://rdrr.io/pkg/missForest/man/missForest.html)
on the sample-by-feature transpose of the assay. This method can be
computationally intensive for large matrices.

## Usage

``` r
impute_random_forest(object, ntree = 100, maxiter = 10, seed = 666)
```

## Arguments

- object:

  A `SummarizedExperiment` with a numeric primary assay.

- ntree:

  Number of trees per forest. Defaults to 100.

- maxiter:

  Maximum number of imputation iterations. Defaults to 10.

- seed:

  Random seed recorded in the processing history. Defaults to 666.

## Value

A `SummarizedExperiment` with missing values imputed.

## Examples

``` r
if (requireNamespace("missForest", quietly = TRUE)) {
  m <- matrix(as.numeric(seq_len(60)), nrow = 10)
  m[cbind(seq_len(3), seq_len(3))] <- NA_real_
  dat <- data.frame(Protein = paste0("P", seq_len(nrow(m))), m)
  names(dat)[-1] <- paste0("S", seq_len(ncol(m)))
  se <- create_se(dat, intensity_cols = seq.int(2, 7))
  impute_random_forest(se, ntree = 5, maxiter = 2, seed = 17)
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
