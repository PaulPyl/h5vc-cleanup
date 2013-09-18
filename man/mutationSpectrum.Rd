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
    An integer specifying the size of the context that should be
    considered (i.e. the length of the prefix and suffix of the variant
    call)}
}
\details{
  This function takes a set of variant calls (SNVs) and a genome object as well
  as a context size and tabulates the number of observed mutations
  stratified by type (refAllele->altAllele) and sequence context
  (i.e. the prefix and suffix of size \code{context} around the variant
  position in the genome)
}
\value{
A table listing the counts of mutations stratified by allele, sequence
  context and sample.
}
\author{
Paul Pyl
}

\examples{
\dontrun{
library(BSgenome.Hsapiens.UCSC.hg19)
ms = mutationSpectrum( variants, Hsapiens, context = 0 ) #count only the
mutations themselves
ms = mutationSpectrum( variants, Hsapiens, context = 2 ) #consider
context of size 1
}
}
