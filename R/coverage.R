binnedCoverage <- function( data, sampledata, gccount = FALSE ){
  ret = rowSums( data$Coverages[sampledata$Column,,] )
  names(ret) = sampledata$Sample[order(sampledata$Column)]
  ret = as.data.frame(t(ret))
  ret$Start = data$h5dapplyInfo$Blockstart
  ret$End = data$h5dapplyInfo$Blockend
  if( gccount ){
    stopifnot( "Reference" %in% names(data) )
    ret$GCCount <- sum( table(data$Reference)[c("1","2")] )
  }
  ret
}
