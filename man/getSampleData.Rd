\name{getSampleData}
\alias{getSampleData}
\alias{setSampleData}
\title{Extracting sample data from a tally file}
\description{
These functions allow reading and writing of sample data to the
HDF5-based tally files. The sample data is stored as group attribute.
}
\usage{
getSampleData( filename, name )
setSampleData( filename, name, sampleData )
}
\arguments{
\item{filename}{ The name of a tally file }
\item{name}{ The name of a group within that tally file, e.g. \code{/ExampleStudy/22} }
\item{sampleData}{A \code{data.frame} with \code{k} rows (one for each
  sample) and columns \code{Type}, \code{Column} and (\code{SampleGroup}
  or \code{Patient}. Additional column will be added as well but are not required.)
}
}
\details{
The returned data.frame contains information about the sample
ids, sample columns in the sample dimension of the dataset.
The type of sample must be one of \code{c("Case","Control")}
to be used with the provided SNV calling function.
Additional relevant per-sample information may be stored here.
}
\value{
\item{sampledata}{A \code{data.frame} with \code{k} rows (one for each
  sample) and columns \code{Type}, \code{Column} and (\code{SampleGroup}
  or \code{Patient}).
}
}
\author{
Paul Pyl
}

\examples{
\dontrun{
  # extract sample data
  sampleData = getSampleData( "data/example.tally.hfs5", "/ExampleStudy/22" )
  # modify patient IDs
  sampleData$Patient = paste( "Example", sampleData$Patient, sep = "" )
  # write back to tally file
  setSampleData( "example.tally.hfs5", "/ExampleStudy/22", sampleData )
}
}
