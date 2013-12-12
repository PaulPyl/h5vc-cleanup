prepareTallyFile <- function( filename, study, chrom, chromlength, nsamples ){
  h5createFile(filename)
  group <- paste( study, chrom, sep = "/" )
  h5createGroup(filename, study) # create the toplevel group first
  h5createGroup(filename, group)
  h5createDataset(filename, paste(group, "Counts", sep = "/"), dims=c(12,nsamples,2,chromlength), storage.mode="integer", level=9) #Creating the Counts group for chromosome 1 with 12 bases, 2 samples, 2 strands and 249250621 positions
  h5createDataset(filename, paste(group, "Deletions", sep = "/"), dims=c(nsamples,2,chromlength), storage.mode="integer", level=9) #Creating the Deletions group for chromosome 1 with 2 samples, 2 strands and 249250621 positions
  h5createDataset(filename, paste(group, "Coverages", sep = "/"), dims=c(nsamples,2,chromlength), storage.mode="integer", level=9) #Creating the Coverages group for chromosome 1 with 2 samples, 2 strands and 249250621 positions
  h5createDataset(filename, paste(group, "Reference", sep = "/"), dims=c(chromlength), storage.mode="integer", level=9) #Creating the Reference group for chromosome 1 with 249250621 positions
  return(TRUE)
}