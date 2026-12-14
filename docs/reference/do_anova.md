# Perform ANOVA-style differential expression across multiple groups

This function takes a `SummarizedExperiment` object and uses group
labels in `colData(object)` to test, for each protein, whether mean
abundance differs across *all* levels of `condition` at once. It uses
limma's moderated F-test (empirical Bayes-shrunk variance, as in
`do_limma_binary`) rather than a classical per-protein
[`aov()`](https://rdrr.io/r/stats/aov.html), which is more robust when
group sizes are small. `condition` must have at least 3 groups; for
exactly 2 groups, use `do_limma_binary` instead.

## Usage

``` r
do_anova(object, condition, covariates = NULL)

# S4 method for class 'SummarizedExperiment'
do_anova(object, condition, covariates = NULL)
```

## Arguments

- object:

  A `SummarizedExperiment` object containing protein intensities and
  metadata.

- condition:

  String: column name in `colData(object)` that holds group labels (\>=
  3 groups).

- covariates:

  Optional character vector: column names in `colData(object)` to use as
  covariates.

## Value

A data frame with metadata, intensities, one log fold change column per
non-reference group (versus an arbitrary baseline group), the omnibus
`F` statistic, `P.Value`, and `adj.P.Val`.

## Methods (by class)

- `do_anova(SummarizedExperiment)`: Method for SummarizedExperiment
  objects.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45),
                  C_1 = c(32, 28, 50), C_2 = c(35, 31, 54))
se <- create_se(dat, intensity_cols = 2:7)
#> `sample_metadata` not provided. Generating a basic version from column names.
do_anova(se, "base_condition")
#>   Protein      A_1      A_2      B_1      B_2      C_1      C_2      B...A
#> 1      P1 3.459432 3.700440 4.392317 4.643856 5.044394 5.169925  0.9381511
#> 3      P3 5.169925 4.954196 5.357552 5.523562 5.672425 5.781360  0.3784963
#> 2      P2 4.392317 4.700440 4.247928 4.000000 4.857981 5.000000 -0.4224148
#>       C...A  AveExpr         F      P.Value    adj.P.Val
#> 1 1.5272239 4.401727 30.779720 4.290793e-14 1.287238e-13
#> 3 0.6648319 5.409837 10.489088 2.783859e-05 4.175788e-05
#> 2 0.3826119 4.533111  9.094226 1.123124e-04 1.123124e-04
```
