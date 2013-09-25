\name{helpers}
\alias{formatGenomicPosition}
\alias{encodeDNAString}
\title{helper functions}
\description{
These functions are helpers for dealing with tally data stored in HDF5 files.
}
\usage{
formatGenomicPosition( x, unit = "Mb", divisor = 1000000, digits = 3,
nsmall = 1 )
encodeDNAString( ds )
}
\arguments{
\item{x}{ Numerical genomic position }
\item{unit}{ Which unit to convert the position to }
\item{divisor}{divisor corresponding to the unit, i.e. 'Mb' ->
  \code{1e6}, 'Kb' -> \code{1e3}}
\item{digits}{number of digits to keep}
\item{nsmall}{nsmall parameter to the format function}
\item{ds}{A DNAString object to be encoded in the HDF5 tally file
  specific encoding of nucleotides.}
}
\details{
  formatGenomicPosition:
  Helps formatting genomic positions for annotating axes in mismatch
  plots etc.

  encodeDNAString:
  This translates a DNAString object into a comaptible encoding that can
  be written to a HDF5 based tally file in the \code{Reference} dataset.
  Since the Python script for generating tallies only sets the Reference
  dataset in positions where mismatches exists updating the Reference
  dataset becomes necessary if one would like to perform analysis
  involving sequence context (GC-bias, mutationSpectrum, etc.)
}
\value{
    formatGenomicPosition:
    formatted genomic position, e.g. "123.4 Mb"

    encodeDNAString:
    A numeric vector encoding the nucleotide sequence provided in
    \code{ds} according to the scheme \code{c("A"=0,"C"=1,"G"=2,"T"=3)}.
}
\author{
Paul Pyl
}

\examples{
formatGenomicPosition(123456789)
\dontrun{
  library(h5vc)
  library(rhdf5)
  library(ShortRead)
   
  tallyFile = "yeast.hfs5"
  study = "/yeast"
  
  chromosomes = subset( h5ls(tallyFile), otype == "H5I_GROUP" & name != "yeast" )$name
  
  #read in the reference
  sc = readFasta("Reference/Saccharomyces_cerevisiae.EF4.73.dna.toplevel.fa")
  sc_ids = sapply( strsplit( as.character(id(sc)), split = " " ), function(x) x[1] )
  
  for( chrom in chromosomes ){
    dss_index = which( sc_ids == chrom )
    group = paste( study, chrom, sep = "/" )
    ref = h5dapply(
      tallyFile,
      group,
      names=c("Reference"),
      blocksize = 100000,
      verbose=TRUE
      )
    ref = unlist(lapply( ref, function(x) x$Reference))
    names(ref) = NULL
    ds = sread(sc)[[dss_index]]
    newref = encodeReference(ds)
    h5write( obj = newref, file = tallyFile, name = paste( group, "Reference", sep = "/" ) )
    print(paste(chrom, "done!"))
  }
}
}
