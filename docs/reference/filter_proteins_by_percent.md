# Filter Proteins by Percentage of Valid Values

A generic function to filter proteins (rows) from a proteomics data
object based on the percentage of samples where they have valid
observations.

## Usage

``` r
filter_proteins_by_percent(
  object,
  percent,
  condition_name = NULL,
  mode = "global"
)

# S4 method for class 'SummarizedExperiment,numeric'
filter_proteins_by_percent(
  object,
  percent,
  condition_name = NULL,
  mode = "global"
)
```

## Arguments

- object:

  A `SummarizedExperiment` object.

- percent:

  The minimum percentage (from 0 to 100) of samples in which a protein
  must have a finite value to be retained.

- condition_name:

  Optional column name in colData defining groups.

- mode:

  Filtering strategy: global (all samples pooled), any (at least one
  group meets the threshold), or all (every group meets the threshold).
  Group-wise modes require condition_name. For differential expression,
  any retains condition-specific proteins. Missingness alone does not
  establish differential abundance.

## Value

A modified object of the same class with proteins filtered.

## Details

A threshold of zero retains all rows, including entirely missing rows.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, NA_real_, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
filter_proteins_by_percent(se, percent = 50, condition_name = "base_condition", mode = "any")
#> Filtering proteins: any mode, 50% threshold.
#> All 3 proteins met the criterion. No proteins were removed.
#> class: SummarizedExperiment 
#> dim: 3 4 
#> metadata(2): creation_method processing_log
#> assays(1): intensities
#> rownames: NULL
#> rowData names(1): Protein
#> colnames(4): A_1 A_2 B_1 B_2
#> colData names(1): base_condition
```
