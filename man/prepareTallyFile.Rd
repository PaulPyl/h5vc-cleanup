\name{prepareTallyFile}
\alias{prepareTallyFile}

\title{prepareTallyFile}
\description{
Function for preparing an HDF5 file for storing tally data
}
\usage{
prepareTallyFile( filename, study, chrom, chromlength, nsamples, maxsamples = nsamples, chunkSize = 50000, compressionLevel = 9 )
}
\arguments{
  \item{filename}{Filename of the HDF5 file that should store the tallies}
  \item{study}{Study identifier which will be used in structuring the file}
  \item{chrom}{Chromosome for which the structure should be generated}
  \item{chromlength}{The length of the chromosom, this will be the size of genomic position dimension}
  \item{nsamples}{Number of samples that will be stored in the file}
  \item{maxsamples}{Maximum Number of samples that can be stored in the file, this relatesto the maxdim property of HDF5 datasets, which is used to specify possible re-sizing of datasets after creation - see \code{http:://www.hdfgroup.org} for details}
  \item{chunkSize}{The size of the chunks used in HDF5 storage, this is specified along the genomic position dimension, by default chunks will always be all data from all samples with the given width along the genomic position dimension}
  \item{compressionLevel}{Compression level to use in the HDF5 file, defaults to \code{9} (highest), use lower numbers to improve access time at the cost of disk space usage }
}
\details{
  This function prepares (and creates if neccessary) an HDF5 file for storing the datasets that are associated with a tally. It creates the required groups and datasets (filled with 0's).
  }
\value{
  Returns \code{TRUE} on success}
\author{
Paul Pyl
}

\examples{
prepareTallyFile( file.path( tempdir(), "test.tally.hfs5" ), "SomeStudy", "ChromosomeB", 1e6, 20 )
}