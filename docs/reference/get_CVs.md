# Calculate Coefficient of Variation (CV) for Protein Groups

Calculates the coefficient of variation (CV) for each protein, grouped
by an experimental condition. The CV is a standardized measure of
dispersion, calculated as the standard deviation divided by the mean,
and is often used to assess the reproducibility of replicates within a
condition group.

## Usage

``` r
get_CVs(object, condition, min_samples = 2)

# S4 method for class 'SummarizedExperiment'
get_CVs(object, condition, min_samples = 2)
```

## Arguments

- object:

  A `SummarizedExperiment` object.

- condition:

  A character string specifying the column name in the `colData` slot
  which defines the replicate groups.

- min_samples:

  The minimum number of replicates in a group required to calculate CVs
  per protein, using finite observed values. Must be an integer of at
  least 2. Insufficient observations yield NA. Defaults to 2.

## Value

A data frame in long format with columns for `Protein`, `CV` (in
percent), and `Condition`.

## Details

Use nonnegative linear-scale MS intensities before log2 transformation
and imputation. CV is 100 times sample SD divided by the arithmetic
mean. A zero mean or insufficient observations yields NA. Recorded
imputed entries are excluded using the original missingness mask.
Objects marked as log2-transformed are rejected; externally transformed
data must not be supplied. SD/mean on log2 intensities is not an
abundance CV. Technical replicate CV reflects precision; biological
replicate CV also includes biological variation. NPX and other log-scale
assays are unsuitable.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2"), A_1 = c(10, 20),
                  A_2 = c(12, NA_real_))
se <- create_se(dat, intensity_cols = 2:3)
#> `sample_metadata` not provided. Generating a basic version from column names.
get_CVs(se, "base_condition")
#> Insufficient observations in group A: 1 protein(s); CV set to NA.
#>   Protein       CV Condition
#> 1      P1 12.85649         A
#> 2      P2       NA         A
```
