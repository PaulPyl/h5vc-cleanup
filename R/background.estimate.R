binAFs <- function( data, sampledata, nbins = 100, bases = 5:8, removeZeros = TRUE, min_cov = 0 ){
  ret = lapply(
    sampledata$Column,
    function(column) {

      tmp = lapply( bases, function(base){
        afs = data$Counts[base,column,,] / data$Coverages[column,,]
        afs[ data$Coverages[column,,] < min_cov ] = NA
        if( removeZeros ){
          afs[afs == 0] = NA
        }
        afs
      })

      as.data.frame( hist( unlist(tmp), plot=FALSE, breaks = seq( 0, 1, 1/nbins ) )[c("counts","mids")] )
    } )
  names(ret) = sampledata$Sample
  return(ret)
}

getMMFs <- function( data, sampledata, bases = 5:8 ){
  ret = lapply(
    sampledata$Column,
    function(column) {
      apply( data$Counts[bases,column,,], 1, function(a) a / data$Coverages[column,,] )
    } )
  names(ret) = sampledata$Sample
  return(ret)
}
