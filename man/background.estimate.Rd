\name{backgroundestimate}
\alias{binAFs}
\alias{getMMFs}
\alias{strandedMMFs}

\title{Estimating the background rate of mismatch frequencies}
\description{
Functions for extracting mismatch and allele frequencies from a tally file.
}
\usage{
binAFs( data, sampledata, nbins = 100, bases = 5:8, removeZeros = TRUE )
getMMFs( data, sampledata, bases = 5:8 )
strandedMMFs( data, sampledata )
}
\arguments{
  \item{data}{The data to work on. Is a \code{list} of \code{array}s
    where the \code{array}s 'Counts' and 'Coverages' are
    required}
  \item{sampledata}{The sampledata describing the cohort}
  \item{nbins}{The number of bins along the allele frequency axis
 g   (allele frequencies are in the interval [0,1]). }
  \item{bases}{Indices for subsetting in the bases dimension of the Counts
    array, 5:8 extracts only those calls made in the middle one of the
    sequencing cycle bins.}
  \item{removeZeros}{Boolean flag specifying if alleles that are not
    present should contribute to the histogram.}
}
\details{
  These functions are helpers for extracting allele/mismatch frequencies
  from a tally file.
  \item{binAFs}{This function returns a list containing one data frame
    per sample specified in \code{sampledata} with the counts and
    bin-mids of the histogram of observed allele frequencies for that
    sample in \code{data$Counts}}
  \item{getMMFs}{This function returns a list containing one array
    per sample specified in \code{sampledata} with the observed mismatch
    frequencies in \code{data$Counts}}
}
\author{
Paul Pyl
}

\examples{
 ## TO DO: add example
}