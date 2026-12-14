# Plot Feature- and Sample-Level Detection Rates

Plot Feature- and Sample-Level Detection Rates

## Usage

``` r
plot_detection_rates(
  object,
  feature_percent = 10,
  sample_percent = 10,
  detection_assay = "detected"
)
```

## Arguments

- object:

  A `SummarizedExperiment` containing a logical detection assay.

- feature_percent:

  Minimum percentage of samples in which a feature must be detected
  before it is used to calculate sample detection rates.

- sample_percent:

  Minimum percentage of retained features that must be detected in a
  sample.

- detection_assay:

  Name of the logical assay. Defaults to `"detected"`.

## Value

A vertically arranged `ggplot` containing independent protein- and
sample-level detection-rate histograms using one-percentage-point bins
and the selected thresholds.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
SummarizedExperiment::assays(se)$detected <-
  SummarizedExperiment::assay(se) > 15
plot_detection_rates(se)
```
