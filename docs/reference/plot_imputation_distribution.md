# Compare Imputed and Observed Abundance Distributions

Compare Imputed and Observed Abundance Distributions

## Usage

``` r
plot_imputation_distribution(object, before = NULL)
```

## Arguments

- object:

  An imputed SummarizedExperiment with protpipe_missing_mask.

- before:

  Optional matched pre-imputation SummarizedExperiment. Supply it for a
  direct comparison, especially after subsequent transformations.

## Value

A list with an overlay histogram (plot), before_plot, after_plot,
sample_plot and per-sample counts (including imputed_fraction).

## Details

Uses the current primary assay and original missingness mask. Observed
and filled values are shown separately; run immediately after
imputation, before subsequent transformations. Counts include unresolved
NA. Histograms show counts, not probability densities.

## Examples

``` r
se <- SummarizedExperiment::SummarizedExperiment(
  assays=list(matrix(c(1,2,NA,4),2)))
plot_imputation_distribution(impute(se, 0))$plot
```
