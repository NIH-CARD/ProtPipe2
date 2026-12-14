# Perform limma differential expression on a SummarizedExperiment

This function takes a `SummarizedExperiment` object and uses group
labels in `colData(object)` to perform differential expression between a
treatment group and a control group. Covariates can be included in the
model design.

## Usage

``` r
do_limma_binary(
  object,
  condition,
  treatment_group,
  control_group,
  covariates = NULL
)

# S4 method for class 'SummarizedExperiment'
do_limma_binary(
  object,
  condition,
  treatment_group,
  control_group,
  covariates = NULL
)
```

## Arguments

- object:

  A `SummarizedExperiment` object containing protein intensities and
  metadata.

- condition:

  String: column name in `colData(object)` that holds group labels.

- treatment_group:

  String: name of treatment group in `condition`.

- control_group:

  String: name of control group in `condition`.

- covariates:

  Optional character vector: column names in `colData(object)` to use as
  covariates.

## Value

A data frame with metadata, intensities, log fold change, p-values, and
adjusted p-values. Includes original observed counts, detection
fractions, imputed counts, and missingness pattern for each contrast
when a ProtPipe missingness mask exists. `imputation_dependent`
indicates at least one group has no observed values but has filled
values. It is not a significance or sensitivity test. Without a mask
these fields are NA because original detection is unknown.

## Methods (by class)

- `do_limma_binary(SummarizedExperiment)`: Method for
  SummarizedExperiment objects.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
do_limma_binary(se, "base_condition", treatment_group = "B", control_group = "A")
#>   Protein      B_1      B_2      A_1      A_2      logFC  AveExpr         t
#> 1      P1 4.392317 4.643856 3.459432 3.700440  0.9381511 4.049011  3.701873
#> 2      P2 4.247928 4.000000 4.392317 4.700440 -0.4224148 4.335171 -1.792769
#> 3      P3 5.357552 5.523562 5.169925 4.954196  0.3784963 5.251309  2.028295
#>      P.Value  adj.P.Val          B n_observed_control n_observed_treatment
#> 1 0.01006601 0.03019804  0.3808543                 NA                   NA
#> 2 0.12317964 0.12317964 -4.6469772                 NA                   NA
#> 3 0.08887342 0.12317964 -4.2156229                 NA                   NA
#>   detection_rate_control detection_rate_treatment n_imputed_control
#> 1                     NA                       NA                NA
#> 2                     NA                       NA                NA
#> 3                     NA                       NA                NA
#>   n_imputed_treatment missingness_pattern imputation_dependent
#> 1                  NA                  NA                   NA
#> 2                  NA                  NA                   NA
#> 3                  NA                  NA                   NA
```
