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
  # loading library and example data
  library(h5vc)
  tallyFile = file.path( tempdir(), "example.tally.hfs5" )
  if( !file.exists(tallyFile) ){
    download.file(
      "http://www.ebi.ac.uk/~pyl/h5vc/data/example.tally.hfs5",
      destfile = tallyFile,
      mode="wb"
    )
  }
  sampleData = getSampleData( tallyFile, "/ExampleStudy/22" )
  # extractting coverage binned at 1000 bases
  data = h5dapply(
    file = tallyFile,
    group = "/ExampleStudy/22",
    names = c( "Coverages" ),
    blocksize = 1000,
    range = c(38900000,39000000),
    FUN = binnedCoverage,
    sampledata = sampleData
  )
  data = do.call(rbind, data)
  rownames(data) = NULL
  head(data)
}