% Generated manually pending roxygen2 regeneration
\name{load_example_ms_inputs}
\alias{load_example_ms_inputs}
\title{Load Example Mass-spectrometry Input Tables}
\usage{
load_example_ms_inputs()
}
\value{A list with \code{intensities} and \code{sample_metadata} data frames.}
\description{Returns a required protein-intensity table and an optional sample-metadata
table. It demonstrates generic mass-spectrometry input and automatic condition
generation from names with replicate suffixes such as \code{Condition_1}.}

\examples{
inputs <- load_example_ms_inputs()
names(inputs)
}
