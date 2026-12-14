# Calculate Feature- and Sample-Level Detection Rates

Calculates detection rates from a logical assay stored in a
`SummarizedExperiment`. Features are evaluated across all samples first.
Sample rates are then calculated using only features that meet the
requested feature threshold. This order prevents consistently undetected
features from making every sample appear to have poor detection.

## Usage

``` r
get_detection_rates(object, feature_percent = 0, detection_assay = "detected")
```

## Arguments

- object:

  A `SummarizedExperiment` containing a logical detection assay.

- feature_percent:

  Minimum percentage of samples in which a feature must be detected
  before it is used to calculate sample detection rates.

- detection_assay:

  Name of the logical assay. Defaults to `"detected"`.

## Value

A data frame with the level, identifier, and detection rate in percent.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
SummarizedExperiment::assays(se)$detected <-
  SummarizedExperiment::assay(se) > 15
get_detection_rates(se)
#>       level  id detection_rate
#> 1   Feature   1       50.00000
#> 2   Feature   2       75.00000
#> 3   Feature   3      100.00000
#> A_1  Sample A_1       66.66667
#> A_2  Sample A_2       66.66667
#> B_1  Sample B_1      100.00000
#> B_2  Sample B_2       66.66667
```
