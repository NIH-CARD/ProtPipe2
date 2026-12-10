% Generated manually for packaged example data
\docType{data}
\name{neuron_differentiation_metadata}
\alias{neuron_differentiation_metadata}
\title{Bundled sample metadata for the neuron differentiation example}
\format{
A data frame with 42 rows and 2 columns:
\describe{
  \item{\code{SampleID}}{Sample names matching the intensity columns in
  \code{neuron_differentiation_intensities}.}
  \item{\code{differentiation_day}}{An ordered factor with levels
  \code{day_0}, \code{day_3}, \code{day_7}, \code{day_10}, \code{day_14},
  \code{day_21}, and \code{day_28}.}
}
}
\source{
Laboratory-generated neuronal differentiation proteomics data described by Reilly et al. (2023).
Original example input: \code{EXAMPLES/basic_example_data/iPSC.csv}.
}
\references{
Reilly L, Lara E, Ramos D, Li Z, et al. (2023). A fully automated FAIMS-DIA mass spectrometry-based proteomic pipeline. Cell Reports Methods, 3(10), 100593.
\doi{10.1016/j.crmeth.2023.100593}.
}
\usage{
data(neuron_differentiation_metadata)
}
\description{
A data frame containing the sample identifiers and ordered differentiation day
labels used with \code{neuron_differentiation_intensities}.
}

\examples{
data(neuron_differentiation_metadata)
head(neuron_differentiation_metadata)
}

\keyword{datasets}
