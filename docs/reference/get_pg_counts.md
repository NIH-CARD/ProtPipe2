# Get Protein Group Counts Per Sample

Calculates the number of non-missing protein groups (or features) for
each sample in a `SummarizedExperiment` object.

## Usage

``` r
get_pg_counts(object)

# S4 method for class 'SummarizedExperiment'
get_pg_counts(object)
```

## Arguments

- object:

  A `SummarizedExperiment` object.

## Value

A data frame with two columns: `Sample` (the sample names) and
`Protein_Groups` (the count of non-NA proteins for that sample).

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
get_pg_counts(se)
#>     Sample Protein_Groups
#> A_1    A_1              3
#> A_2    A_2              3
#> B_1    B_1              3
#> B_2    B_2              3
```
