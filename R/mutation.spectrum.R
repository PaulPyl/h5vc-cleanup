allowedEvents = c("A>C", "A>G", "A>T", "C>G", "C>T", "G>T")
revcompEvents = c("T>G", "T>C", "T>A", "G>C", "G>A", "C>A")
eventMap = c( allowedEvents, allowedEvents )
names(eventMap) = c( allowedEvents, revcompEvents )

mutationSpectrum <- function( data, sampledata ){
  counts = data$Counts
  ref = data$Reference
  ret = matrix(
    rep(0, 6*nrow(sampledata)), #one row per sample
    ncol = 6, #six possible mutation states
    dimnames = list( sampledata$Sample, allowedEvents ) # rownames are sample ids, colnames are mutations
    )
  for( i in 1:nrow( sampledata ) ){
    tmp = counts[5:8,,,sampledata$Column[i]] #only central seq-cycle bin
    tmp = tmp[,1,] + tmp[,2,]
    for( j in 1:ncol(tmp)){
      if(sum(tmp[,j]) > 0){
        ltzero = which(tmp[,j]>0)
        events = eventMap[ paste( bases[ltzero], bases[ref[j]+1], sep=">" ) ]
        ret[ i, events ] = ret[ i, events ] + tmp[ltzero,j]
      }
    }
  }
  return(ret)
}
