tallyBAM = function(file, chr, start, stop, q=25, head.clip = 0, max.depth=1000000, verbose=FALSE){
  region = paste(chr,":",start,"-",stop, sep="")
  result = .C("_tallyBAM",
              as.character(file),
              as.character(chr),
              as.integer(start),
              as.integer(stop),
              vector("integer",(stop-start+1)*15*2),
              as.integer(q),
              as.integer(2),
              as.integer(head.clip),
              as.integer(max.depth),
              as.integer(verbose),
              PACKAGE="h5vc"
  )[[5]]
  a <- array(
       result,
       dim = c(stop - start + 1, 15, 2),
       dimnames = list( NULL, paste( c("A","C","G","T","-"), rep( c("front","mid","back"), each=5 ), sep="." ), c("+","-"))
     )
  #TODO: consider taking this apart into different arrays and returning a list in the same shape as h5dapply / h5readBlock would
  return(a)
#   m <- matrix(
#     result,
#     nrow = stop -start +1,
#     dimnames = list( NULL, c( paste( c("A","C","G","T","-"), rep( c("front","mid","back"), each=5 )), paste( c("a","c","g","t","_"), rep( c("front","mid","back"), each=5 )) ))
#   )
#   return(m)
}