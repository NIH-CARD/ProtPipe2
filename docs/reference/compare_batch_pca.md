# Compare PCA Before and After Batch Correction

Compare PCA Before and After Batch Correction

## Usage

``` r
compare_batch_pca(before, after, batch, condition)
```

## Arguments

- before, after:

  Matched SummarizedExperiment objects, with finite primary assays.

- batch:

  Column name of the batch variable.

- condition:

  Column name of the biological condition.

## Value

A list of two ggplot objects and their PCA results.

## Details

Separate standardized PCAs use the same features with nonzero variance
in both objects. Axes may rotate and explained variance may differ. This
is exploratory QC, not evidence that biological effects have been
preserved.

## Examples

``` r
m <- matrix(c(1,3,2,4,5,2,4,7,8,6,9,5),3)
colnames(m) <- paste0("S",1:4)
se <- SummarizedExperiment::SummarizedExperiment(assays=list(m),
  colData=S4Vectors::DataFrame(Batch=c("A","A","B","B"),Group=c("X","Y","X","Y")))
compare_batch_pca(se,se,"Batch","Group")$before
```
