% Generated manually because this source tree is maintained without roxygen2 at build time.
\name{export_protpipe_results}
\alias{export_protpipe_results}
\title{Export a Reproducible ProtPipe2 Analysis Bundle}
\usage{
export_protpipe_results(object, output_dir = ".", prefix = "protpipe", overwrite = FALSE)
}
\arguments{
  \item{object}{A \code{SummarizedExperiment} created or processed by ProtPipe2.}
  \item{output_dir}{Directory in which to create the export bundle. It must already exist.}
  \item{prefix}{File-name prefix for the exported files.}
  \item{overwrite}{Whether existing files with the selected prefix may be overwritten.}
}
\value{
Invisibly, a named character vector of created file paths.
}
\description{
Writes the processed abundance matrix, feature annotations, sample annotations,
processing report, and complete \code{SummarizedExperiment} object to a single
directory. This makes an analysis performed in the Shiny application inspectable
and repeatable in a local R session.
}
\details{
The primary abundance assay is exported without changing its values. In
particular, Olink NPX and SomaScan RFU values remain separate from the logical
\code{detected} assay used for platform-aware detection filtering.
}
\examples{
data("protpipe_example_se")
out_dir <- tempfile("protpipe-export-")
dir.create(out_dir)
tryCatch(export_protpipe_results(protpipe_example_se, output_dir = out_dir),
         finally = unlink(out_dir, recursive = TRUE))
}
