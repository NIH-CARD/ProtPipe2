% Generated manually pending roxygen2 regeneration
\name{plot_pg_intensity_density}
\alias{plot_pg_intensity_density}
\alias{plot_pg_intensity_density,SummarizedExperiment-method}
\title{Plot Sample-wise Protein Intensity Densities}
\usage{
plot_pg_intensity_density(object)
}
\arguments{
  \item{object}{A \code{SummarizedExperiment} object.}
}
\value{A \code{ggplot2} density plot.}
\description{Draws a density curve for each sample's finite protein intensities.
Linear-scale assays are displayed on a log10 scale without altering stored
abundance values; log2-scale assays remain on their existing scale.}

\examples{
dat <- data.frame(Protein = c("P1", "P2", "P3"),
                  A_1 = c(10, 20, 35), A_2 = c(12, 25, 30),
                  B_1 = c(20, 18, 40), B_2 = c(24, 15, 45))
se <- create_se(dat, intensity_cols = 2:5)
plot_pg_intensity_density(se)
}
