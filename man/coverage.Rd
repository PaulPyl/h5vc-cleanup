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
A list with .......
}
\references{
}
\author{
Paul Pyl
}

\examples{
 ## TO DO: add example
}