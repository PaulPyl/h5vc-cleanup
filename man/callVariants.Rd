\name{callVariants}
\alias{callVariantsPairedFancy}
\alias{callVariantsPairedSimple}
\alias{vcConfParams}
\alias{callDeletionsPaired}
\title{Variant calling}
\description{
These functions implement various attempts at variant calling.
}
\usage{
callVariantsPairedSimple( data, sampledata, cl = vcConfParams() )
callVariantsPairedFancy( data, sampledata, cl = vcConfParams() )
callDeletionsPaired( data, sampledata, cl = vcConfParams() )

vcConfParams(
  minStrandCov = 5,
  maxStrandCov = 200,
  minStrandAltSupport = 2,
  maxStrandAltSupportControl = 0,
  minStrandDelSupport = 2,
  maxStrandDelSupportControl = 0,
  minStrandCovControl = 5,
  maxStrandCovControl = 200,
  bases = 5:8,
  returnDataPoints = FALSE
)
}
\arguments{
\item{data}{A \code{list} with elements \code{Counts} (a 4d
  \code{integer} array of size [1:12, 1:2, 1:k, 1:n]), 
  \code{Coverage} (a 3d \code{integer} array of size [1:2, 1:k, 1:n]),
  \code{Deletions} (a 3d \code{integer} array of size [1:2, 1:k, 1:n]),
  \code{Reference} (a 1d \code{integer} vector of size [1:n]) -- see Details.}
\item{sampledata}{A \code{data.frame} with \code{k} rows (one for each
  sample) and columns \code{Type}, \code{Column} and (\code{SampleGroup}
  or \code{Patient}). The tally file should contain this information as
  a group attribute, see \code{getSampleData} for an example.}
\item{cl}{A list with parameters used by the variant calling
  functions. Such a list can be produced, for instance, by a call to
  \code{vcConfParams}.}
\item{minStrandCov}{Minimum coverage per strand in the case sample.}
\item{maxStrandCov}{Maximum coverage per strand in the case sample.}
\item{minStrandCovControl}{Minimum coverage per strand in the control sample.}
\item{maxStrandCovControl}{Maximum coverage per strand in the control sample.}
\item{minStrandAltSupport}{Minimum support for the alternative allele
  per strand in the case sample. This should be 1 or higher.}
\item{maxStrandAltSupportControl}{Maximum support for the alternative allele
  per strand in the control sample. This should usually be 0.}
\item{minStrandDelSupport}{Minimum support for the deletion
  per strand in the case sample. This should be 1 or higher.}
\item{maxStrandDelSupportControl}{Maximum support for the deletion
  per strand in the control sample. This should usually be 0.}
\item{bases}{Indices for subsetting in the bases dimension of the Counts
array, 5:8 extracts only those calls made in the middle one of the
sequencing cycle bins.}
\item{returnDataPoints}{Boolean flag to specify that a GRanges object
  with the variant calls should be returned. If \code{returnDataPoints
    == FALSE} only the variant positions are returned.}
}
\details{
Explain the elements of \code{data} and the meaning of the indices \code{k}, \code{n} and the other dimensions.

Explain what \code{callVariantsPairedSimple} does.

Explain what \code{callVariantsPairedFancy} does.

Explain what \code{vcConfParams} does.

Explain what \code{strandedMMFs} does.

Explain what \code{binnedCoverage} does.
}
\value{
The result is either a list of positions with SNVs / deletions or a
\code{GRanges} / \code{data.frame} containing the calls themselves with
annotations.
}
\author{
Paul Pyl
}

\examples{
 ## TO DO: add example
}
