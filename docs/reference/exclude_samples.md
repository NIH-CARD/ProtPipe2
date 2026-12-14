# Exclude Selected Samples

Removes explicitly selected samples while preserving all remaining
assays and metadata. The exclusion is recorded in the processing log.

## Usage

``` r
exclude_samples(object, samples)
```

## Arguments

- object:

  A `SummarizedExperiment` object.

- samples:

  Character vector of sample names to exclude.

## Value

A `SummarizedExperiment` without the selected samples.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
exclude_samples(se, samples = "A_1")
#> class: SummarizedExperiment 
#> dim: 3 3 
#> metadata(2): creation_method processing_log
#> assays(1): intensities
#> rownames: NULL
#> rowData names(1): Protein
#> colnames(3): A_2 B_1 B_2
#> colData names(1): base_condition
```
