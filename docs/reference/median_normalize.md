# Median Normalization of Proteomics Data

Performs median normalization on the quantitative data within a
`SummarizedExperiment` object. This method corrects for systematic,
sample-specific biases (e.g., differences in sample loading or
instrument sensitivity) to make the samples more comparable.

The function calculates the median intensity for each sample (column)
and the median of those medians (the "global median"). On a linear
scale, each sample is adjusted multiplicatively to the global median.
For an object already marked as log2 transformed, samples are centered
additively instead.

## Usage

``` r
median_normalize(object)

# S4 method for class 'SummarizedExperiment'
median_normalize(object)
```

## Arguments

- object:

  A `SummarizedExperiment` object

## Value

A `SummarizedExperiment` object with the abundance data in the `assay`
slot normalized by the median-centering method.

## Details

The scale-aware adjustment preserves the input abundance scale.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
median_normalize(se)
#> class: SummarizedExperiment 
#> dim: 3 4 
#> metadata(2): creation_method processing_log
#> assays(1): intensities
#> rownames: NULL
#> rowData names(1): Protein
#> colnames(4): A_1 A_2 B_1 B_2
#> colData names(1): base_condition
```
