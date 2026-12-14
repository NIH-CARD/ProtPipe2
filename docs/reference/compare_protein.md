# Creates a ggplot bar chart comparing the intensity of a single protein either across all samples or grouped by a condition.

Creates a ggplot bar chart comparing the intensity of a single protein
either across all samples or grouped by a condition.

## Usage

``` r
compare_protein(
  object,
  prot,
  prot_meta_col = NULL,
  condition = NULL,
  selected_groups = NULL
)

# S4 method for class 'SummarizedExperiment'
compare_protein(
  object,
  prot,
  prot_meta_col = NULL,
  condition = NULL,
  selected_groups = NULL
)
```

## Arguments

- object:

  The `SummarizedExperiment` object.

- prot:

  A string specifying the name of the protein to plot.

- prot_meta_col:

  A string naming the column in the `rowData` slot to search for the
  protein. Defaults to the first column.

- condition:

  (Optional) A string naming the column in the `colData` slot to group
  samples by.

- selected_groups:

  (Optional) A character vector of group names to filter by. Only used
  if 'condition' is provided.

## Value

A ggplot object.

## Methods (by class)

- `compare_protein(SummarizedExperiment)`: Method for
  SummarizedExperiment objects.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
compare_protein(se, prot = "P1", prot_meta_col = "Protein")
```
