# Calculate per-protein Spearman correlations

Computes Spearman correlations between each protein and a numeric sample
variable after log2 transformation if needed. Assay missing values must
be resolved first. No covariate adjustment is performed; use
[`do_linear_model()`](https://nih-card.github.io/ProtPipe2/docs/reference/do_linear_model.md)
for adjusted regression.

## Usage

``` r
do_comparison_continuous(object, condition)

# S4 method for class 'SummarizedExperiment'
do_comparison_continuous(object, condition)
```

## Arguments

- object:

  A SummarizedExperiment object

- condition:

  Column name in colData(object) used as the continuous predictor

## Value

A data frame with metadata, intensities, rho, P.Value and BH adj.P.Val

## Methods (by class)

- `do_comparison_continuous(SummarizedExperiment)`: Method for
  SummarizedExperiment objects.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
SummarizedExperiment::colData(se)$Age <- c(20, 30, 40, 50)
do_comparison_continuous(se, "Age")
#>   Protein      A_1      A_2      B_1      B_2  rho    P.Value adj.P.Val
#> 1      P1 3.459432 3.700440 4.392317 4.643856  1.0 0.08333333 0.2500000
#> 2      P2 4.392317 4.700440 4.247928 4.000000 -0.8 0.33333333 0.3333333
#> 3      P3 5.169925 4.954196 5.357552 5.523562  0.8 0.33333333 0.3333333
```
