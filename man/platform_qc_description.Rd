\name{platform_qc_description}
\alias{platform_qc_description}
\title{Describe Platform-Aware Quality Control}
\usage{
platform_qc_description(platform)
}
\arguments{
\item{platform}{One of \code{"Olink"}, \code{"SomaScan"}, or \code{"Standard Matrix"}.}
}
\value{
A single character string.
}
\description{
Returns the quality-control and detection definition used by ProtPipe2 for a
supported proteomics platform. This is useful when writing analysis reports or
providing the same guidance as the Shiny application.
}
\examples{
platform_qc_description("Olink")
}
