# Removes duplicate analytes

Given a prot_meta column name, it will remove rows so that each value in
the column is unique. For each row the analyte with 1) the lowest
missing values and 2) the greatest median intensity will be kept.

## Usage

``` r
filter_unique_proteins(object, col = NULL)

# S4 method for class 'SummarizedExperiment,character'
filter_unique_proteins(object, col = NULL)
```

## Arguments

- object:

  A `SummarizedExperiment` object.

- col:

  a column name of the rowData slot

## Value

A `SummarizedExperiment` object.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
filter_unique_proteins(se, col = "Protein")
#> class: SummarizedExperiment 
#> dim: 3 4 
#> metadata(2): creation_method processing_log
#> assays(1): intensities
#> rownames: NULL
#> rowData names(1): Protein
#> colnames(4): A_1 A_2 B_1 B_2
#> colData names(1): base_condition
```
