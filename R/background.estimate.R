binAFs <- function( data, sampledata, nbins = 100, bases = 5:8, removeZeros = TRUE ){
  ret = lapply(
    sampledata$Column,
    function(column) {
      tmp = apply( data$Counts[bases,column,,], 1, function(a) a / data$Coverages[column,,] )
      if( removeZeros ){
        tmp = tmp[ tmp > 0 ]
      }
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


#ggplot(melt(x, id.vars=c("mids"))) + geom_bar(aes(mids,value), stat="identity") + facet_grid(L1 ~ L2)
