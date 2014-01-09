prepareForHDF5 <- function( counts, reference = NULL ){
  ret <- list()
  ret$Counts <- counts[,-c(grep("-", dimnames(counts)[[2]])),]
  ret$Coverages <- apply( ret$Counts, c(1,3), sum)
  ret$Deletions <- counts[,c("-.front","-.mid","-.back"),]
  if( !is.null(reference) ){
    ref <- encodeDNAString( reference ) + 1
  }else{
    ref <- apply(ret$Counts[,1:4,1] + ret$Counts[,1:4,2] + ret$Counts[,5:8,1] + ret$Counts[,5:8,2] + ret$Counts[,9:12,1] + ret$Counts[,9:12,2], 1, which.max)
  }
  for( i in seq(length(ref))){
    ret$Counts[i,ref[i],] <- 0
    ret$Counts[i,(ref[i] + 4),] <- 0
    ret$Counts[i,(ref[i] + 8),] <- 0
  }
  ret$Reference <- ref - 1 #the tally file encodes the reference as A=0,C=1,G=2,T=3
  ret$Counts <- aperm( ret$Counts, perm = c(2,3,1))
  ret$Coverages <- t(ret$Coverage)
  ret$Deletions <- apply(ret$Deletions,c(3,1), sum)
  return(ret)
}