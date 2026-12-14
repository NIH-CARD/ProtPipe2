# Plot Sample-wise Protein Intensity Densities

Draws a density curve for each sample's finite protein intensities.
Linear-scale assays are displayed on a log10 scale without altering
stored abundance values; log2-scale assays remain on their existing
scale.

## Usage

``` r
plot_pg_intensity_density(object)
```

## Arguments

- object:

  A `SummarizedExperiment` object.

## Value

A `ggplot2` density plot.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
plot_pg_intensity_density(se)
```
