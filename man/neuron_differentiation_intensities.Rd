% Generated manually for packaged example data
\docType{data}
\name{neuron_differentiation_intensities}
\alias{neuron_differentiation_intensities}
\title{Bundled intensity table for the neuron differentiation example}
\format{
A data frame with protein metadata columns followed by one column per sample
intensity measurement.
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
data(neuron_differentiation_intensities)
}
\description{
A data frame of protein group annotations and sample intensities from the
bundled neuron differentiation example dataset.
}

\examples{
data(neuron_differentiation_intensities)
dim(neuron_differentiation_intensities)
}

\keyword{datasets}
