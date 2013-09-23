\name{helpers}
\alias{formatGenomicPosition}
\title{helper functions}
\description{
These functions are helpers for dealing with tally data stored in HDF5 files.
}
\usage{
formatGenomicPosition( x, unit = "Mb", divisor = 1000000, digits = 3, nsmall = 1 )
}
\arguments{
\item{x}{ Numerical genomic position }
\item{unit}{ Which unit to convert the position to }
\item{divisor}{divisor corresponding to the unit, i.e. 'Mb' ->
  \code{1e6}, 'Kb' -> \code{1e3}}
\item{digits}{number of digits to keep}
\item{nsmall}{nsmall parameter to the format function}
}
\details{
Helps formatting genomic positions for annotating axes in mismatch plots etc.
}
\value{
formatted genomic position, e.g. "123.4 Mb"
}
\author{
Paul Pyl
}

\examples{
formatGenomicPosition(123456789)
}
