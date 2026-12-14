# Plot a Sample Correlation Heatmap

Creates a heatmap of pairwise sample correlations, calculated via the
Spearman method. The function includes a "smart sorting" feature to
correctly order axes based on numeric parts of labels (e.g., "Day1",
"Day2", "Day10").

## Usage

``` r
plot_correlation_heatmap(
  object,
  order_by = NULL,
  label_by = NULL,
  num_features = NULL
)

# S4 method for class 'SummarizedExperiment'
plot_correlation_heatmap(
  object,
  order_by = NULL,
  label_by = NULL,
  num_features = NULL
)
```

## Arguments

- object:

  A `SummarizedExperiment` object.

- order_by:

  Optional. A character string specifying a column in the condition slot
  by which to order the samples on the heatmap axes. If the column
  contains numeric parts, a natural sort is applied.

- label_by:

  Optional. A character string specifying a column in the condition slot
  to use for relabeling the heatmap axes.

- num_features:

  Optional. The number of most variable proteins to use for the
  correlation calculation. If `NULL` (the default), all proteins are
  used.

## Value

A `ggplot` object representing the heatmap.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
plot_correlation_heatmap(se)
```
