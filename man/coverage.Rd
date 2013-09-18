\name{Coverage}
\alias{binnedCoverage}
\title{Coverage analysis}
\description{
Functions to do analyses based on coverage
}
\usage{
binnedCoverage( data, sampledata )
}

\arguments{
\item{data}{A \code{list} with element \code{Coverage} (a 3d \code{integer} array of size [1:2, 1:k, 1:n])}
\item{sampledata}{A \code{data.frame} with \code{k} rows (one for each
  sample) and columns \code{Type}, \code{Column} and (\code{SampleGroup}
  or \code{Patient}). The tally file should contain this information as
  a group attribute, see \code{getSampleData} for an example.}
}
\details{
  Explanations:

  This computes the per sample coverage in a given bin (determined by
  the width of \code{data}).
  This feature is not implemented yet!
}
\value{
  Returns a \code{data.frame} with columns containing the coverage with
  the current bin for all samples provided in \code{sampledata}.
  The binsize is determined by the \code{blocksize} argument given to
  \code{h5dapply} when this function is run directly on a tally file.
}
\author{
Paul Pyl
}

\examples{
 ## Have a look at the vignettes for example of how to use this function.
}