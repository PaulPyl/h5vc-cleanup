\name{applyTallies}
\alias{applyTallies}
\title{Preparing the results of tallyBAM for writing to an HDF5 tally file}
\description{
This function tallies a set of bam files and prepares the data for writing to an HDF5 tally file.
}
\usage{
applyTallies( bamfiles, chrom, start, stop, q=25, ncycles = 0, max.depth=1000000, prepForHDF5 = TRUE, reference = NULL, stratifyDeletions = FALSE, BPPARAM = SerialParam())
}
\arguments{
  \item{bamfiles}{A character vector of filenames of the bam files that should be tallies. Note that for   writing to an HDF5 file the order of this vector must match the order of the Column field in the sampledata object that corresponds to the dataset - see \code{\link{setSampleData}} for details.}
  \item{prepForHDF5}{Boolean flag to specify whether the data shall be structured for compatibility with the HDF5 tally file format. See the details section of this manual page.}
  \item{reference}{A DNAString object containing the reference sequence corresponding to the region that is described in the counts array -- if this is \code{NULL} a consensus vote will be used to estimate the reference at any given position, this means you cannot detect variants with AF >= 0.5 anymore}
  \item{stratifyDeletions}{Boolean flag to specify if deletion counts should be stratified by sequencing cycle or not - default is \code{FALSE} - note that dataset in the tally file must have compatible dimensions.}
  \item{chrom}{Chromosome in which to tally}
  \item{start}{ First position of the tally }
  \item{stop}{ Last position of the tally }
  \item{q}{quality cut-off for considering a base call}
  \item{ncycles}{number of sequencing cycles form the front and back of the read that should be considered unreliable - used for stratifying the nucleotide counts}
  \item{max.depth}{only tally a position if there are less than this many reads overlapping it - can prevent long runtimes in unreliable regions}
  \item{BPPARAM}{BPPARAM object to be passed to the \code{\link[BiocParallel]{bplapply}} call used to apply along the filenames - see \code{BiocParallel} documentation for details }
}
\details{
This is a wrapper function for applying \code{\link{tallyBAM}} to a set of bam files specified in the \code{bamfiles} argument. If \code{prepForHDF5} is not true the result is equivalent to calling \code{tallyBAM} with \code{lapply} on the file names, otherwise the resulting data structure has the same layout as the return value of \code{\link{h5readBlock}} and can be written to an HDF5 tally file directly. The order or samples along the sample dimension is the same as the order of the file names (i.e. the order of the \code{bamfiles} argument).
}
\value{
  A list with slots containing the \code{Counts},\code{Coverages},\code{Deletions} and \code{Reference} datasets for the given sample if \code{prepForHDF5} is true, a list of 3D-arrays (Nucleotide x Strand x Position) otherwise.
}
\author{
Paul Pyl
}
\examples{
library(h5vc)
files <- c("NRAS.AML.bam","NRAS.Control.bam")
bamFiles <- file.path( system.file("extdata", package = "h5vcData"), files)
chrom = "1"
startpos <- 115247090
endpos <- 115259515
theData <- applyTallies( bamFiles, chr = chrom, start = startpos, stop = endpos, ncycles = 10 )
str(theData)
}
