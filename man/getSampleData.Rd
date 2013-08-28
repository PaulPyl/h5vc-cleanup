\name{getSampleData}
\alias{getSampleData}
\title{Extracting sample data from a tally file}
\description{
These functions allow reading and writing of sample data to the
HDF5-based tally files. The sample data is stored as group attribute.
}
\usage{
getSampleData( filename, name )
%setSampleData( filename, name, sampledata )
}
\arguments{
\item{filename}{ The name of a tally file }
\item{name}{ The name of a group within that tally file, e.g. \code{/ExampleStudy/22} }
% \item{sampledata}{A \code{data.frame} with \code{k} rows (one for each
%   sample) and columns \code{Type}, \code{Column} and (\code{SampleGroup}
%   or \code{Patient}).
% }
}
\details{
Explain the elements of \code{sampledata}
}
\value{
\item{sampledata}{A \code{data.frame} with \code{k} rows (one for each
  sample) and columns \code{Type}, \code{Column} and (\code{SampleGroup}
  or \code{Patient}).
}
}
\references{
}
\author{
Paul Pyl
}

\examples{
\dontrun{
  sampleData = getSampleData( "data/example.tally.hfs5", "/ExampleStudy/22" )
  # extract sample data
  sampleData$Patient = paste( "Example", sampleData$Patient, sep = "" )
  # modify patient IDs
  setSampleData( "example.tally.hfs5", "/ExampleStudy/22", sampleData )
  # write back to tally file
}
}
