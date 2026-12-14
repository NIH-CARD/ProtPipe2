# Impute from a Down-Shifted Normal Distribution

Performs sample-wise (default) or protein-wise imputation by drawing
random values from a normal distribution that is shifted to the left and
narrower than the distribution of observed values.

This method assumes that missing values are primarily from proteins with
low abundance (i.e., below the detection limit). The default `shift` and
`scale` values are based on those used in the Perseus analysis platform.

## Usage

``` r
impute_left_dist(
  object,
  shift = 1.8,
  scale = 0.3,
  seed = 666,
  method = "sample"
)

# S4 method for class 'SummarizedExperiment'
impute_left_dist(
  object,
  shift = 1.8,
  scale = 0.3,
  seed = 666,
  method = "sample"
)
```

## Arguments

- object:

  A `SummarizedExperiment` object containing data with missing values.

- shift:

  A numeric value specifying how many standard deviations to shift the
  mean of the distribution for imputed values. Default is 1.8.

- scale:

  A numeric value to scale the standard deviation of the distribution
  for imputed values. Default is 0.3.

- seed:

  A non-negative integer random seed recorded in the processing history.
  Defaults to 666.

- method:

  Either 'sample' (default, column-wise) or 'protein' (legacy
  distribution scope).

## Value

A `SummarizedExperiment` object with missing values imputed from a
simulated low-abundance distribution.

## Details

Imputation across all samples can attenuate condition-specific
differences. An entirely missing group is not evidence of zero
abundance. The default is recommended for DIA data when missingness is
plausibly driven by low abundance; it is not a universal missingness
model for Olink or SomaScan. This imputation method should be applied to
log-transformed data, as the underlying assumption of a normal
distribution is more appropriate in log space. Protein-wise imputation
leaves rows with fewer than two observations missing. Sample-wise
imputation fits each column independently and leaves entirely missing
features and columns with fewer than two observations or zero SD
missing. Both methods operate on the log2 scale. If no log2 processing
step is recorded, the function assumes linear intensities, emits a
message and applies log2(x + 1). Already log2-transformed external
inputs must have a log2 processing step recorded before calling this
function. Negative log2 values are valid and are not clipped. The
returned assay is log2 scaled. For either method, draws have mean mu -
shift \* SD and SD scale \* SD. These are estimates, not measured
detection limits. A fully missing condition can yield
imputation-dependent fold changes and p-values. The original missingness
mask is stored in the protpipe_missing_mask assay.

## Examples

``` r
# Create linear-scale data with NAs
raw_data <- data.frame(
  Gene = c("GENEA", "GENEB", "GENEC"),
  SampleA = c(25.1, 28.5, 23),
  SampleB = c(25.5, 28.9, 24),
  SampleC = c(NA, 28.7, 23.5)
)

se <- create_se(raw_data)
#> `intensity_cols` not provided. Detecting numeric columns as intensity data.
#> `sample_metadata` not provided. Generating a basic version from column names.

imputed_obj <- impute_left_dist(se, seed = 666)
#> No log2 scale recorded; assuming linear intensities and applying log2(x + 1) before left-shift imputation. Already log2-transformed inputs must be marked as such.
cat("Data after imputation:\n")
#> Data after imputation:
print(SummarizedExperiment::assay(imputed_obj))
#>       SampleA  SampleB  SampleC
#> [1,] 4.705978 4.727920 4.444494
#> [2,] 4.882643 4.902074 4.892391
#> [3,] 4.584963 4.643856 4.614710
```
