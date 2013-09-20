binAFs <- function( data, sampledata, nbins = 100, bases = 5:8, removeZeros = TRUE, min_cov = 0 ){
  ret = lapply(
    sampledata$Column,
    function(column) {
      tmp = apply( data$Counts[bases,column,,], 1, function(a) a / data$Coverages[column,,] )
      if( removeZeros ){
        tmp = tmp[ tmp > 0 ]
      }
      cov_filt = data$Coverages[column,,] > min_cov
      cov_filt = array( rep(cov_filt, length(bases)), dim = dim(tmp) )
      tmp = tmp[cov_filt]
      as.data.frame( hist( tmp, plot=FALSE, breaks = seq( 0, 1, 1/nbins ) )[c("counts","mids")] )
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
