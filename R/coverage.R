## binnedCoverage <- function( data, sampledata ){
##   cases = which( sampledata$Type == "Case" )
##   names(cases) <- sampledata$Sample[cases]
##   lapply(cases, function(i) {
##     case_column    = sampledata$Column[i]
##     control_column = with(sampledata, Column[ (Patient == Patient[i]) & (Type == "Control") ])
        
##     if( length(control_column) != 1 ){
##       msg = paste("More than one 'Control' sample for patient:", sampledata$Patient[i])
##       con = textConnection("tmpstr", open="w"); tmpstr=""; sink(con); print(sampledata); sink()
##       msg = paste(msg, "'sampledata' is:", paste(tmpstr, collapse="\n"), sep="\n") 
##       stop(msg)
##     }
    
##     ret = data$Coverages[ c( control_column, case_column ), , ]
##     dimnames(ret) <- list( c("Control","Case"), c("+","-"), NULL )
##     ret = as.data.frame(t(apply( ret, c(1,2), sum )))
##     ret$Sample = sampledata$Sample[i]
##     ret$Start = data$h5dapplyInfo$Blockstart
##     ret
##   })
## }

binnedCoverage <- function( data, sampledata ){
  ret = rowSums( data$Coverages )
  names(ret) = sampledata$Sample[order(sampledata$Column)]
  ret = as.data.frame(t(ret))
  ret$Start = data$h5dapplyInfo$Blockstart
  ret
}
