\name{mutationSpectra}
\alias{mutationSpectrum}
\alias{bases}

\title{Mutation spectrum analyses}

\description{ These functions help in analyses of mutation spectra}
\usage{
mutationSpectrum( variantCalls, genome, context = 1 )

bases
}

\arguments{
  \item{variantCalls}{
    A \code{GRanges} object that can be the output of a call to a
    \code{callVariants} function. Must have the following metadata
    columns:
    - \code{altAllele}
    - \code{refAllele}
    - \code{caseSample}
  }
  \item{genome}{
    A BSgenome object, e.g. \code{Hsapiens}
  }
  \item{context}{
    An integer specifying the size ofthe context that should be
    considered (i.e. the length of the prefix and suffix of the variant
    call)}
}
\details{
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
