# Check if a Processing Step has been Applied

Scans an object's processing history to determine if a step with a
specific name has already been performed. This is useful for preventing
redundant operations or for enforcing a required order of preprocessing
steps.

## Usage

``` r
has_step(object, step_name)
```

## Arguments

- object:

  An S4 object containing a `processing` slot (list).

- step_name:

  A character string specifying the unique name of the step to check for
  (e.g., `"log2_transform"`).

## Value

A logical value: `TRUE` if a log entry with the given `step_name` exists
in the object's history, `FALSE` otherwise.

## Examples

``` r
dat <- data.frame(Protein = "P1", A_1 = 10, A_2 = 12)
se <- create_se(dat, intensity_cols = 2:3)
#> `sample_metadata` not provided. Generating a basic version from column names.
has_step(log2_transform(se), "log2_transform")
#> [1] TRUE
```
