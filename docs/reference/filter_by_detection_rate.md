# Filter Features and Samples by Detection Rate

Retains features meeting a user-defined detection rate and then retains
samples meeting a second detection rate among those features. The
primary abundance assay is subset without replacing values below the
platform reference or imputing new values.

## Usage

``` r
filter_by_detection_rate(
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

A filtered `SummarizedExperiment` with its original measured values.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
SummarizedExperiment::assays(se)$detected <-
  SummarizedExperiment::assay(se) > 15
filter_by_detection_rate(se)
#> class: SummarizedExperiment 
#> dim: 3 4 
#> metadata(2): creation_method processing_log
#> assays(2): intensities detected
#> rownames: NULL
#> rowData names(1): Protein
#> colnames(4): A_1 A_2 B_1 B_2
#> colData names(1): base_condition
```
