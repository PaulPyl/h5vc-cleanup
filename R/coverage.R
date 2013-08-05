binnedCoverage <- function( data, sampledata ){
  cases = which( sampledata$Type == "Case" )
  names(cases) <- sampledata$Sample[cases]
  lapply(cases, function(i) {
    case_column    = sampledata$Column[i]
    control_column = with(sampledata, Column[ (Patient == Patient[i]) & (Type == "Control") ])
        
    if( length(control_column) != 1 ){
      msg = paste("More than one 'Control' sample for patient:", sampledata$Patient[i])
      con = textConnection("tmpstr", open="w"); tmpstr=""; sink(con); print(sampledata); sink()
      msg = paste(msg, "'sampledata' is:", paste(tmpstr, collapse="\n"), sep="\n") 
      stop(msg)
    }
    
    return( c( Control = sum( data$Coverages[control_column,,], Case = data$Coverages[case_column,,] ) ) )      
  })
}
