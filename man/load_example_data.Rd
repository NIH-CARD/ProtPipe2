% Generated manually pending roxygen2 regeneration
\name{load_example_data}
\alias{load_example_data}
\title{Load a Platform-specific ProtPipe2 Example}
\usage{
load_example_data(platform = c("ms", "olink", "somascan"))
}
\arguments{
  \item{platform}{One of \code{"ms"}, \code{"olink"}, or \code{"somascan"}.}
}
\value{A ready-to-analyse \code{SummarizedExperiment}.}
\description{Loads a small mass-spectrometry example bundled with ProtPipe2,
an Olink NPX example supplied by OlinkAnalyze, or a SomaScan ADAT example
supplied by SomaDataIO. The examples demonstrate package behavior and are not
intended to support biological conclusions.}

\examples{
se <- load_example_data("ms")
dim(se)
}
