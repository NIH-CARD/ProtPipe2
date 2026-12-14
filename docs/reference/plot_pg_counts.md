# Plot Protein Group Counts

Generates a bar plot showing the number of identified protein groups per
sample. The plot can either show counts for each individual sample, or
show the summarized mean and standard deviation for samples grouped by a
condition.

## Usage

``` r
plot_pg_counts(object, condition = NULL, flagged_samples = NULL)

# S4 method for class 'SummarizedExperiment'
plot_pg_counts(object, condition = NULL, flagged_samples = NULL)
```

## Arguments

- object:

  A `SummarizedExperiment` object.

- condition:

  Optional. A character string specifying a column name in the `colData`
  slot. If provided, samples will be grouped by this variable and the
  plot will show the mean and standard deviation of counts per group. If
  `NULL` (the default), each sample is plotted individually.

- flagged_samples:

  Optional character vector of sample names to highlight when plotting
  individual samples.

## Value

A `ggplot` object.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
plot_pg_counts(se)
```
