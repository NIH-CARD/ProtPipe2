# Filter Outlier Samples Based on Protein Counts

This function identifies and removes entire samples that are considered
outliers based on the total number of non-missing proteins identified
within them.

The method calculates the mean and standard deviation of protein counts
across all samples. A sample is flagged as an outlier if its total
protein count falls outside the range defined by a specified number of
standard deviations (`sds`) from the mean.

## Usage

``` r
filter_outlier_samples(object, sds = 3)

# S4 method for class 'SummarizedExperiment'
filter_outlier_samples(object, sds = 3)
```

## Arguments

- object:

  A `SummarizedExperiment` object.

- sds:

  The number of standard deviations from the mean protein count to use
  as the outlier threshold. Defaults to 3.

## Value

A `SummarizedExperiment` object with the outlier samples removed.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
filter_outlier_samples(se)
#> INFO: Tolerating protein group counts in the range [3,3]
#> class: SummarizedExperiment 
#> dim: 3 4 
#> metadata(2): creation_method processing_log
#> assays(1): intensities
#> rownames: NULL
#> rowData names(1): Protein
#> colnames(4): A_1 A_2 B_1 B_2
#> colData names(1): base_condition
```
