binnedCoverage <- function( data, sampledata ){
  ret = rowSums( data$Coverages )
  names(ret) = sampledata$Sample[order(sampledata$Column)]
  ret = as.data.frame(t(ret))
  ret$Start = data$h5dapplyInfo$Blockstart
  ret
}
