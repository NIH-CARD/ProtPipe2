# Diagnose Batch and Covariate Associations Before Correction

Screens sample metadata for potential confounding without changing the
assay.

## Usage

``` r
diagnose_batch(object, batch, covariates)
```

## Arguments

- object:

  A SummarizedExperiment.

- batch:

  Character vector of categorical batch column names.

- covariates:

  Character vector of biological or clinical column names. Numeric
  columns are continuous; encode categorical numeric codes as factors.

## Value

A list containing association_table, heatmap, count_tables,
count_heatmaps, composition_plots and design_diagnostics. No assay is
modified. The condition number is the ratio of extreme singular values
of centered, scaled non-intercept design columns; large values indicate
possible near collinearity, not a universal rejection threshold.
Composition plots show within-batch proportions among pairwise complete
samples.

## Details

Categorical associations use uncorrected Cramer's V, sqrt(chi-square /
(n \* min(r-1,c-1))). Continuous associations use the correlation ratio,
sqrt(between-group sum of squares / total sum of squares). Both range
from zero to one but are not directly equivalent. Pairwise complete
observations are used; constant variables return NA. Sparse tables and
many batch levels can inflate associations. The additive design uses
complete cases across all requested variables. Rank deficiency indicates
non-identifiable coefficients; full rank does not guarantee precise
estimates or absence of confounding.

## Examples

``` r
se <- SummarizedExperiment::SummarizedExperiment(
  assays = list(matrix(1:12, 3)),
  colData = S4Vectors::DataFrame(Batch = c('A','A','B','B'),
                               Disease = c('X','Y','X','Y')))
diagnose_batch(se, 'Batch', 'Disease')$association_table
#>   batch covariate     method association n n_missing label
#> 1 Batch   Disease Cramer's V           0 4         0  0.00
```
