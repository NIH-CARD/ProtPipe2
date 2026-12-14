# Log2 Transformation of Protein Intensity Values

Applies a base-2 logarithmic transformation to protein intensity values
using a pseudocount of 1.

## Usage

``` r
log2_transform(object)

# S4 method for class 'SummarizedExperiment'
log2_transform(object)
```

## Arguments

- object:

  A `SummarizedExperiment` object containing protein intensity values on
  the linear scale.

## Value

A `SummarizedExperiment` object containing log2-transformed intensity
values and updated processing history.

## Details

Each intensity value x is transformed as `log2(x + 1)`. The pseudocount
prevents undefined logarithms for zero intensities. Zero values are
transformed to zero, and missing values (NA) remain unchanged.

This method is intended for non-negative intensity values on the
original linear scale.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
log2_transform(se)
#> class: SummarizedExperiment 
#> dim: 3 4 
#> metadata(2): creation_method processing_log
#> assays(1): intensities
#> rownames: NULL
#> rowData names(1): Protein
#> colnames(4): A_1 A_2 B_1 B_2
#> colData names(1): base_condition
```
