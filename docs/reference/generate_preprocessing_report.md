# Generate Markdown Report of Preprocessing Steps

Takes a SummarizedExperiment object with a populated `processing_log` in
its metadata and writes a Markdown file summarizing the preprocessing
steps in order.

## Usage

``` r
generate_preprocessing_report(object, output_file = "preprocessing_report.md")
```

## Arguments

- object:

  A SummarizedExperiment object.

- output_file:

  A character string giving the name of the output Markdown file.

## Value

Invisibly returns the file path to the Markdown report.

## Examples

``` r
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
#> `sample_metadata` not provided. Generating a basic version from column names.
path <- tempfile(fileext = ".md")
generate_preprocessing_report(se, output_file = path)
#> Warning: No processing log found in metadata(object)$processing_log.
unlink(path)
```
