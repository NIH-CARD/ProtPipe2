# Plot Sample-wise Protein Intensity Boxplots

Generates one boxplot per sample to compare protein-intensity
distributions and medians. A dashed horizontal line marks the overall
median intensity. This quality-control plot can reveal distribution
shifts that may warrant normalization or investigation of outlier
samples.

## Usage

``` r
plot_pg_intensities(object)

# S4 method for class 'SummarizedExperiment'
plot_pg_intensities(object)
```

## Arguments

- object:

  A `SummarizedExperiment` object.

## Value

A `ggplot` object showing an intensity boxplot for each sample.
Linear-scale assays are displayed on a log10 axis without changing the
stored values; assays already marked as log2 are displayed on their
existing scale.

## Examples

``` r
# Create sample data
raw_data <- data.frame(
  Gene = c("GENEA", "GENEB", "GENEC", "GENED"),
  SampleA = c(100, 200, 150, 120),
  SampleB = c(110, 210, 160, 130), # Slightly higher than A
  SampleC = c(250, 500, 400, 300)   # Higher median and spread
)
se <- create_se(raw_data)
#> `intensity_cols` not provided. Detecting numeric columns as intensity data.
#> `sample_metadata` not provided. Generating a basic version from column names.

# Generate the sample intensity boxplots
p <- plot_pg_intensities(se)
if (interactive()) {
  print(p)
}
```
