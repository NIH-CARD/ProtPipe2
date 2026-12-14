# Retain proteins present in a specified group of a `SummarizedExperiment` object

Filters the object to retain only proteins that are present (finite,
non-missing) in at least one sample within each unique group of the
specified condition.

## Usage

``` r
filter_overlap(object, condition_name)

# S4 method for class 'SummarizedExperiment,character'
filter_overlap(object, condition_name)
```

## Arguments

- object:

  A `SummarizedExperiment` object

- condition_name:

  A character string specifying the column name in the `colData` slot to
  group samples by.

## Value

A new, modified `SummarizedExperiment` object containing only the
overlapping proteins.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
filter_overlap(se, "base_condition")
#> Starting overlap analysis for condition: 'base_condition'
#>   - Group 'A': Found 3 present proteins.
#>   - Group 'B': Found 3 present proteins.
#> Found 3 proteins present across all groups.
#> class: SummarizedExperiment 
#> dim: 3 4 
#> metadata(2): creation_method processing_log
#> assays(1): intensities
#> rownames: NULL
#> rowData names(1): Protein
#> colnames(4): A_1 A_2 B_1 B_2
#> colData names(1): base_condition
```
