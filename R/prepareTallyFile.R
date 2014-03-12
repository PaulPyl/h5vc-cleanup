prepareTallyFile <- function( filename, study, chrom, chromlength, nsamples, maxsamples = nsamples, chunkSize = 50000, compressionLevel = 9 ){
  if( chromlength < chunkSize ){
    chunkSize <- chromlength
    message(paste("Chromosome length smaller than designated chunkSize, reducing chunkSize to:", chunkSize))
  }
  if( file.exists(filename) ){
    message(paste("File", filename, "exists") )  
  }else{
    h5createFile(filename)  
  }
  group <- paste( study, chrom, sep = "/" )
  h5createGroup(filename, study) # create the toplevel group first
  h5createGroup(filename, group)
  h5createDataset(filename, paste(group, "Counts", sep = "/"), dims=c(12,nsamples,2,chromlength), maxdims=c(12,maxsamples,2,chromlength), storage.mode="integer", chunk = c(12,nsamples,2,chunkSize), level=compressionLevel) #Creating the Counts group 
  h5createDataset(filename, paste(group, "Deletions", sep = "/"), dims=c(nsamples,2,chromlength), maxdims=c(maxsamples,2,chromlength), storage.mode="integer", chunk = c(nsamples,2,chunkSize), level=compressionLevel) #Creating the Deletions group
  h5createDataset(filename, paste(group, "Coverages", sep = "/"), dims=c(nsamples,2,chromlength), maxdims=c(maxsamples,2,chromlength), storage.mode="integer", chunk = c(nsamples,2,chunkSize), level=compressionLevel) #Creating the Coverages group
  h5createDataset(filename, paste(group, "Reference", sep = "/"), dims=c(chromlength), storage.mode="integer", chunk = c(chunkSize), level=compressionLevel) #Creating the Reference group
  return(TRUE)
}