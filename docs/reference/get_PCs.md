# Calculate Principal Components Analysis (PCA)

Performs a principal component analysis (PCA) on the samples within a
`SummarizedExperiment` object.

## Usage

``` r
get_PCs(object, condition = NA)

# S4 method for class 'SummarizedExperiment'
get_PCs(object, condition = NA)
```

## Arguments

- object:

  A `SummarizedExperiment` object. The first assay is used.

- condition:

  A character string specifying the column name in `colData(object)` to
  use for grouping the samples in the output. If `NA` (the default),
  groups are inferred from sample names by removing numeric suffixes.

## Value

A list with two elements:

- `summary`:

  A data.table with the standard deviation, proportion of variance, and
  cumulative proportion for each component.

- `components`:

  A data frame with the all available PCA scores for each sample, along
  with their assigned condition.

## Details

This function expects data that has already been cleaned and imputed.
Missing values (`NA`) will cause the PCA to fail. It is also highly
recommended to perform log-transformation and normalization before PCA.
The function will automatically remove proteins (rows) with zero
variance across samples before running the analysis (variance \<= 1e-9).
PCA uses centered, unit-variance-scaled features and requires at least
two samples and two retained features. Infinite values are rejected.

## Methods (by class)

- `get_PCs(SummarizedExperiment)`: Method for SummarizedExperiment
  objects.

## Examples

``` r
# --- Create a sample SummarizedExperiment object ---
set.seed(666)
counts <- matrix(rnorm(100 * 6, mean = 10, sd = 2), nrow = 100, ncol = 6)
colnames(counts) <- paste0("Sample_", rep(c("A","B"), each=3), "_", 1:3)
sample_info <- data.frame(
  row.names = colnames(counts),
  Group = rep(c("A", "B"), each = 3)
)
se <- SummarizedExperiment::SummarizedExperiment(assays = list(log_intensities = counts),
                           colData = sample_info)

# --- Run PCA, specifying the group variable ---
pca_results <- get_PCs(se, condition = "Group")
head(pca_results$components)
#>                  PC1        PC2        PC3        PC4        PC5           PC6
#> Sample_A_1 -4.404367  5.4536859 -5.6190832  0.9255670 -2.3366665 -3.316073e-15
#> Sample_A_2 -5.922743 -4.2860615  4.4558075 -0.2580676 -3.8076465 -3.246879e-15
#> Sample_A_3  4.856711  5.3866380  5.6426430  2.1090624 -0.4772079 -3.618964e-15
#> Sample_B_1  3.546397 -4.9151063 -3.1160439  5.9101532  1.0199765 -2.777168e-15
#> Sample_B_2  5.387240 -1.7820982 -2.1957426 -6.6368106 -1.6658255 -2.497400e-15
#> Sample_B_3 -3.463237  0.1429421  0.8324191 -2.0499043  7.2673699 -2.203142e-15
#>                Sample Condition
#> Sample_A_1 Sample_A_1         A
#> Sample_A_2 Sample_A_2         A
#> Sample_A_3 Sample_A_3         A
#> Sample_B_1 Sample_B_1         B
#> Sample_B_2 Sample_B_2         B
#> Sample_B_3 Sample_B_3         B
```
