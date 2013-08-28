\name{h5dapply}
\alias{h5dapply}

\title{h5dapply}
\description{
The central function of the h5vc package, allows an apply operation
along common dimensions of datasets in a tally file.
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
  Explanations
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