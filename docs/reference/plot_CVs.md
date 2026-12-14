# Plot Coefficient of Variation (CV) Distributions

Generates a violin or jitter plot to visualize the distribution of
protein CVs for each experimental condition. This plot is useful for
comparing the reproducibility and technical variance across different
sample groups.

## Usage

``` r
plot_CVs(object, condition, plot_type = "violin", min_samples = 2)

# S4 method for class 'SummarizedExperiment'
plot_CVs(object, condition, plot_type = "violin", min_samples = 2)
```

## Arguments

- object:

  A `SummarizedExperiment` object.

- condition:

  A character string specifying the column name in the `colData` slot
  which defines the replicate groups.

- plot_type:

  The type of plot to generate. Must be either `"violin"` (the default,
  which also includes a narrow boxplot) or `"jitter"`.

- min_samples:

  The minimum number of replicates required within a group. Insufficient
  observations per protein yield NA and are not plotted. Defaults to 2.

## Value

A `ggplot` object.

## Details

Uses the linear-scale CV definition in
[`get_CVs()`](https://nih-card.github.io/ProtPipe2/docs/reference/get_CVs.md).
If no valid CVs exist, returns an empty plot with an explanatory
subtitle.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2"), A_1 = c(10, 20),
                  A_2 = c(12, 24))
se <- create_se(dat, intensity_cols = 2:3)
#> `sample_metadata` not provided. Generating a basic version from column names.
plot_CVs(se, "base_condition", plot_type = "jitter")
```
