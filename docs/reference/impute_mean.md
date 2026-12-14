# Impute Missing Values with Feature Summaries

Replaces genuinely missing values with the mean or median of the
observed values for the same protein or feature. Observed values,
including valid negative values on log2 scales, are preserved.
All-missing features remain NA. Mean and median imputation can attenuate
condition-specific differences.

## Usage

``` r
impute_mean(object)

impute_median(object)
```

## Arguments

- object:

  A `SummarizedExperiment` with a numeric primary assay.

## Value

A `SummarizedExperiment` with missing values imputed.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, NA_real_, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
impute_mean(se)
#> class: SummarizedExperiment 
#> dim: 3 4 
#> metadata(2): creation_method processing_log
#> assays(2): intensities protpipe_missing_mask
#> rownames: NULL
#> rowData names(1): Protein
#> colnames(4): A_1 A_2 B_1 B_2
#> colData names(1): base_condition
impute_median(se)
#> class: SummarizedExperiment 
#> dim: 3 4 
#> metadata(2): creation_method processing_log
#> assays(2): intensities protpipe_missing_mask
#> rownames: NULL
#> rowData names(1): Protein
#> colnames(4): A_1 A_2 B_1 B_2
#> colData names(1): base_condition
```
