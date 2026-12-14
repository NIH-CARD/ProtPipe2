# Mean Normalization of Proteomics Data

Corrects for sample-specific biases by scaling each sample (column) to
have the same mean abundance.

This method aligns each sample mean to a global mean. It uses
multiplicative scaling for linear intensities and additive centering for
data already marked as log2 transformed.

## Usage

``` r
mean_normalize(object)

# S4 method for class 'SummarizedExperiment'
mean_normalize(object)
```

## Arguments

- object:

  A `SummarizedExperiment` object

## Value

A `SummarizedExperiment` object with its data normalized by the
mean-centering method.

## Details

The scale-aware adjustment preserves the input abundance scale.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
mean_normalize(se)
#> class: SummarizedExperiment 
#> dim: 3 4 
#> metadata(2): creation_method processing_log
#> assays(1): intensities
#> rownames: NULL
#> rowData names(1): Protein
#> colnames(4): A_1 A_2 B_1 B_2
#> colData names(1): base_condition
```
