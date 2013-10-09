\name{mismatchPlot}
\alias{mismatchPlot}

\title{mismatchPlot}
\description{
Plotting function that returns a \code{ggplot2} object representing the
mismatches and coverages of the specified samples in the specified region.
}
\usage{
mismatchPlot( data, sampledata, samples=sampledata$Sample, windowsize, position )
}
\arguments{
  \item{data}{ The data to be plotted. Returned by \code{h5dapply}. Must
  be centered on \code{position} and extend by \code{windowsize} in each
  direction}
  \item{sampledata}{ The sampledata for the cohort represented by
    \code{data}. Returned by \code{getSampleData} }
  \item{samples}{A character vector listing the names of samples to be
    plotted, defaults to all samples as described in \code{sampledata}}
  \item{windowsize}{Size of the window in which to plot on each
    side. The total interval that is plotted will be
    [position-windowsize,position+windowsize]}
  \item{position}{The position at which the plot shall be centered}
}
\details{
  Creates a plot centered on \code{position} using the coverage and
  mismatch counts stored in \code{data}, annotating it with sample
  information provided in the data.frame \code{sampledata} and showing
  all samples listed in \code{sample}.
}
\value{
  A \code{ggplot} object containing the mismatch plot, this can be used
  like any other ggplot object, i.e. additional layers and styles my be
  applied by simply adding them to the plot.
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
  position = 29979629
  windowsize = 30
  samples = sampleData$Sample[sampleData$Patient == "Patient8"]
  data = h5dapply(
    file = tallyFile,
    group = "/ExampleStudy/16",
    names = c("Coverages", "Counts", "Deletions"),
    blocksize = windowsize * 3,
    range = c(position - windowsize, position + windowsize)
  )[[1]]
  print(sampleData)
  p = mismatchPlot(
    data = data,
    sampledata = sampleData,
    samples = samples,
    windowsize = windowsize,
    position = position
  )
  print(p)
}