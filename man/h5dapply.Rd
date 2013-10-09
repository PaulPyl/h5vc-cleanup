\name{h5dapply}
\alias{h5dapply}

\title{h5dapply}
\description{
This is the central function of the h5vc package, allows an apply
operation along common dimensions of datasets in a tally file.
}
\usage{
h5dapply( filename, group, blocksize, FUN = function(x) x, ... , names, dims, range, verbose = FALSE)
}
\arguments{
  \item{filename}{ The name of a tally file to process }
  \item{group}{The name of a group in that tally file }
  \item{blocksize}{The size of the blocks in which to process the data
    (integer) }
  \item{FUN}{The function to apply to each block, defaults to
    \code{function(x) x}, which returns the data as is (a list of
    arrays) }
  \item{names}{The names of the datasets to extract,
    e.g. \code{c("Counts","Coverages")}}
  \item{dims}{The dimension to apply along for each dataset in the same
    order as \code{names}, these should correspond to compatible
    dimensions between the datsets.}
  \item{range}{The range along the specified dimensions which should be
    processed, this allows for limiting the apply to a specific region
    or set of samples, etc.}
  \item{verbose}{Boolean flag that controls the amount of messages being
    printed by \code{h5dapply}}
  \item{...}{Further parameters to be handed over to \code{FUN}}
}
\details{
This function applys parameter \code{FUN} to blocks along a specified
axis within the tally file, group and specified datasets. It creates a
list of arrays (one for each dataset) and processes that list with the
function \code{FUN}.

This is by far the most essential and powerful function within this
package since it allows the user to execute their own analysis functions
on the tallies stored within the HDF5 tally file.
}
\value{
A list with one entry per block, which is the result of applying
\code{FUN} to the datasets specified in the parameter \code{names}
within the block.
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
  sampleData = getSampleData( tallyFile, "/ExampleStudy/16" )
  # check the available samples and sampleData
  print(sampleData)
  #extract coverage using h5dapply
  data = h5dapply(
    file = tallyFile,
    group = "/ExampleStudy/16",
    names = c( "Coverages" ),
    blocksize = 1000,
    range = c(29000000,29010000),
    FUN = function(x) rowSums(x$Coverages),
    verbose = TRUE
    )
  coverages = do.call( rbind, data )
  colnames(coverages) = sampleData$Sample[order(sampleData$Column)]
  coverages
}