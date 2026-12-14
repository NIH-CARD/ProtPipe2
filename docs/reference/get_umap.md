# Calculate UMAP Dimensionality Reduction

Performs Uniform Manifold Approximation and Projection (UMAP) on the
samples to generate a 2D embedding. This is a powerful non-linear method
for visualizing sample relationships. This function serves as a wrapper
for the [`umap::umap`](https://rdrr.io/pkg/umap/man/umap.html) function.

## Usage

``` r
get_umap(object, condition = NA, neighbors = 15, seed = NULL, ...)

# S4 method for class 'SummarizedExperiment'
get_umap(object, condition = NA, neighbors = 15, seed = NULL, ...)
```

## Arguments

- object:

  A `SummarizedExperiment` object. The data should be imputed.

- condition:

  A character string specifying the column name in the `colData` to use
  for labeling points. If `NA` (the default), it will attempt to guess
  groups from sample names.

- neighbors:

  The size of the local neighborhood UMAP will look at. This is a key
  hyperparameter affecting the balance between local and global
  structure. Defaults to 15; must be between 2 and the sample count
  minus one.

- seed:

  Optional non-negative integer seed. NULL preserves caller-controlled
  randomness. An explicit seed restores the caller's RNG state on exit.

- ...:

  Reserved; additional arguments are not supported.

## Value

A `data.table` with columns for `Sample`, `UMAP1`, `UMAP2`, and
`Condition`.

## Details

This function expects clean, imputed data. Missing values (`NA`) will
cause an error. For meaningful results, it is highly recommended to use
data that has been log-transformed and normalized.

**Important:** UMAP is a stochastic algorithm, meaning it will produce
slightly different results each time it is run. Supply seed = 666 or
set.seed(666) before calling this function for reproducibility within
the same environment.

This function requires the `umap` package to be installed from CRAN.

## Methods (by class)

- `get_umap(SummarizedExperiment)`: Method for SummarizedExperiment
  objects.

## Examples

``` r
if (requireNamespace("umap", quietly = TRUE)) {
  m <- outer(seq_len(12), seq_len(10),
             function(i, j) sin(i * j) + cos(i + j))
  dimnames(m) <- list(paste0("P", seq_len(12)),
                      paste0("S", seq_len(10)))
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(m))
  get_umap(se, neighbors = 3, seed = 42)
}
#>     Sample      UMAP1      UMAP2 Condition
#>     <char>      <num>      <num>    <char>
#>  1:     S1 -0.2943428  1.6051351        S1
#>  2:     S2 -1.5292323  0.9701084        S2
#>  3:     S3  0.6601751 -1.3452550        S3
#>  4:     S4  0.8562601 -2.8321657        S4
#>  5:     S5  0.6091470 -2.2952160        S5
#>  6:     S6  0.2352243  1.2836922        S6
#>  7:     S7  0.4146378  2.0112883        S7
#>  8:     S8 -0.2549452  2.2566668        S8
#>  9:     S9 -1.7676546  0.3193110        S9
#> 10:    S10  1.0707306 -1.9735651       S10
```
