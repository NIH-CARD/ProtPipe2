# Calculate Pairwise Sample Correlations

Computes a pairwise correlation matrix for all samples based on their
protein intensity profiles. The result is returned in a long "tidy"
format data table.

## Usage

``` r
get_sample_correlation(object, method = "spearman", num_features = NULL)

# S4 method for class 'SummarizedExperiment'
get_sample_correlation(object, method = "spearman", num_features = NULL)
```

## Arguments

- object:

  A `SummarizedExperiment` object.

- method:

  The correlation method to use. Can be one of `"spearman"` (the
  default), `"pearson"`, or `"kendall"`.

- num_features:

  Optional. The number of most variable proteins to use for the
  correlation calculation. If `NULL` (the default), all proteins are
  used.

## Value

A `data.table` with three columns: `SampleA`, `SampleB`, and a third
column named for the method used (e.g., `Spearman`), containing the
pairwise correlation coefficients.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
get_sample_correlation(se)
#>     SampleA SampleB Spearman
#>      <fctr>  <fctr>    <num>
#>  1:     A_1     A_1      1.0
#>  2:     A_2     A_1      1.0
#>  3:     B_1     A_1      0.5
#>  4:     B_2     A_1      0.5
#>  5:     A_1     A_2      1.0
#>  6:     A_2     A_2      1.0
#>  7:     B_1     A_2      0.5
#>  8:     B_2     A_2      0.5
#>  9:     A_1     B_1      0.5
#> 10:     A_2     B_1      0.5
#> 11:     B_1     B_1      1.0
#> 12:     B_2     B_1      1.0
#> 13:     A_1     B_2      0.5
#> 14:     A_2     B_2      0.5
#> 15:     B_1     B_2      1.0
#> 16:     B_2     B_2      1.0
```
