\name{detect_proteomics_platform}
\alias{detect_proteomics_platform}
\title{Detect the Proteomics Platform for an Input File}
\usage{
detect_proteomics_platform(file_path)
}
\arguments{
\item{file_path}{Path to an input file.}
}
\value{
One of \code{"SomaScan"}, \code{"Olink"}, or \code{"Standard Matrix"}.
}
\description{
Classifies a supported input file before import. ADAT files are identified as
SomaScan; tabular files containing the required Olink NPX fields are identified
as Olink; all other supported tabular files are treated as generic processed
protein-abundance matrices.
}
\examples{
path <- tempfile(fileext = ".csv")
writeLines(c("Protein,S1,S2", "P1,10,20"), path)
tryCatch(detect_proteomics_platform(path), finally = unlink(path))
}
