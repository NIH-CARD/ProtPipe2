# Detect the Proteomics Platform for an Input File

Classifies a supported input file before import. ADAT files are
identified as SomaScan; tabular files containing the required Olink NPX
fields are identified as Olink; all other supported tabular files are
treated as generic processed protein-abundance matrices.

## Usage

``` r
detect_proteomics_platform(file_path)
```

## Arguments

- file_path:

  Path to an input file.

## Value

One of `"SomaScan"`, `"Olink"`, or `"Standard Matrix"`.

## Examples

``` r
path <- tempfile(fileext = ".csv")
writeLines(c("Protein,S1,S2", "P1,10,20"), path)
tryCatch(detect_proteomics_platform(path), finally = unlink(path))
#> [1] "Standard Matrix"
```
