# Plot a Volcano Plot for Correlation Results

This function generates a volcano plot based on the correlation
coefficient rho and adjusted p-values. It highlights genes that pass the
specified thresholds for rho and FDR (false discovery rate). Optionally,
it can label genes of interest or the top up/downregulated genes.

## Usage

``` r
plot_correlation_volcano(
  DT.original,
  label_col = NULL,
  rho_threshold = 0.35,
  fdr_threshold = 0.01,
  labelgene = NULL,
  adj = TRUE
)
```

## Arguments

- DT.original:

  A data frame containing the correlation results. It should have
  columns `rho` and `adj.P.Val` (or `P.Value` when `adj = FALSE`).

- label_col:

  The column name (as a string) used for labeling genes in the plot.
  Default is `NULL`. If `NULL`, the function will select the first
  column of `DT.original` for labeling.

- rho_threshold:

  A numeric value representing the threshold for rho (default is 0.35).
  Features with rho greater than or equal to this value are labeled as
  "Positive", and genes with logFC less than or equal to the negative of
  this value are labeled as "Negative".

- fdr_threshold:

  A numeric value representing the false discovery rate (FDR) threshold
  (default is 0.01). Genes with an adjusted p-value greater than or
  equal to this threshold will be labeled as "Others".

- labelgene:

  A character vector of gene names to be labeled in the plot (default is
  `NULL`). If provided, only these genes will be labeled in the plot.

- adj:

  A boolean. Set to true to use adj.P.Val for the y axis (default) and
  false to use P.Value. Zero p-values are bounded at the smallest
  positive normal double for plotting only.

## Value

A `ggplot2` object representing the volcano plot.

## Examples

``` r
de <- data.frame(Genes = c("P1", "P2", "P3"),
                 rho = c(0.8, -0.7, 0), adj.P.Val = c(0.001, 0.002, 0.5))
plot_correlation_volcano(de)
```
