\name{h5vc-package}
\alias{h5vc-package}
\alias{h5vc}
\docType{package}
\title{
Managing alignment tallies using a hdf5 backend
}
\description{
  This package contains functions to interact with tally data from NGS
  experiments that is stored in HDF5 files. For detail see vignettes
  shipped with this package.
}
\details{
\tabular{ll}{
Package: \tab h5vc\cr
Type: \tab Package\cr
Version: \tab 0.0.11\cr
Date: \tab 2013-09-19\cr
License: \tab GPL (>= 3)\cr
}
This package is desgned to facilitate the analysis of genomics data
through tallies stored in a HDF5 file.
Within a HDF5 file the tally is simply a table of
bases times genomic positions listing for each position the count of
each base observed as a mismatch in the sample at any given position.
Strand and sample are additional dimension in this array, which leads to
a 4D-array called 'Counts'. The total coverage is stored in a separate
array of 3 dimensions (Sample x Strand x Genomic Position) called
'Coverages', there is a 3 dimensional 'Deletions' array and a 1D-vector
encoding the reference base ('Reference'). Those 4 arrays are stored as
datasets within a HDF5 tally file in which the group-structure of the
tally file encodes for the organisatorial levels of 'Study' and
'Chromosome'. For details on the layout of HDF5 files visit
(http://www.hdfgroup.org), a short description is given in the
vignettes.

Creating those HDF5 tally files can be accomplished from within R
(though no ready-to-use implementation exists so far). However we
provide a Python script that will generate a tally file from a set of
.bam files. The workflow is described in the vignette 'Creating Tallies
with h5py/Python'

}
\author{
Paul Pyl
Maintainer: Paul Pyl pyl@embl.de
}

\references{
}

\examples{
\dontrun{
library(h5vc)
library(rhdf5)
# Listing the contents of a tally file
tallyFile = "example.tally.hfs5"
h5ls(tallyfile)
study = "/ExampleStudy"
chrom = "22"
group = paste( study, chrom, sep="/" )
#Getting the sample data stored for a given study and chromosome
getSampleData( tallyFile, group )
}
}
