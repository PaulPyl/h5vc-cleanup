\name{callVariants}
\alias{callVariantsPairedFancy}
\alias{callVariantsPairedSimple}
\alias{vcConfParams}

\title{Variant calling}
\description{
These functions implement various attempts at variant calling.
}
\usage{
callVariantsPairedSimple( data, sampledata, cl = vcConfParams() )
callVariantsPairedFancy( data, sampledata, cl = vcConfParams() )

vcConfParams(
  minStrandCov = 5,
  maxStrandCov = 200,
  minStrandAltSupport = 2,
  maxStrandAltSupportControl = 0,
  bases = 5:8,
  returnDataPoints = FALSE,
  mmfCutOff = 0)
}

\arguments{
\item{data}{A \code{list} with elements \code{Counts} (a 4d \code{integer} array of size [1:12, 1:2, 1:k, 1:n]), 
  \code{Coverage} (a 3d \code{integer} array of size [1:2, 1:k, 1:n]),
  \code{Deletions} (a 3d \code{integer} array of size [1:2, 1:k, 1:n]),
  \code{Reference} (a 1d \code{integer} vector of size [1:n]) -- see Details.}
\item{sampledata}{A \code{data.frame} with \code{k} rows (one for each sample) and columns \code{Type}, \code{Column} and 
  (\code{SampleGroup} or \code{Patient}).}
\item{cl}{A list with parameters used by the variant calling functions. Such a list can be produced, for instance, by a call to \code{vcConfParams}.}
}
\details{
Explain the elements of \code{data} and the meaning of the indices \code{k}, \code{n} and the other dimensions.

Explain what \code{callVariantsPairedSimple} does.

Explain what \code{callVariantsPairedFancy} does.

Explain what \code{vcConfParams} does.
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
