vcConfParams <- function(
  minStrandCov = 5,
  maxStrandCov = 200,
  minStrandAltSupport = 2,
  maxStrandAltSupportControl = 0,
  bases = 5:8 ){
  return(
    list(
      minStrandCov = minStrandCov,
      maxStrandCov = maxStrandCov,
      minStrandAltSupport = minStrandAltSupport,
      maxStrandAltSupportControl = maxStrandAltSupportControl,
      bases = bases
      )
    )
}

callVariants <- function( data, sampledata, cl = vcConfParams() ){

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
    
    caseCounts      = data$Counts[cl$bases,case_column,,]
    controlCounts   = data$Counts[cl$bases,control_column,,]
    caseCoverage    = data$Coverages[case_column,,]
    controlCoverage = data$Coverages[control_column,,]
      
    cov_filter = (caseCoverage[1,] >= cl$minStrandCov &
        caseCoverage[1,] <= cl$maxStrandCov &
        caseCoverage[2,] >= cl$minStrandCov &
        caseCoverage[2,] <= cl$maxStrandCov)
      
    count_filter = (caseCounts[,1,] >= cl$minStrandAltSupport &
        caseCounts[,2,] >= cl$minStrandAltSupport &
        controlCounts[,1,] <= cl$maxStrandAltSupportControl &
        controlCounts[,2,] <= cl$maxStrandAltSupportControl)
      
    combined_filter = matrix(
        rep( cov_filter, dim(count_filter)[1] ),
        nrow = dim(count_filter)[1], byrow=TRUE ) & count_filter

    which(colSums( combined_filter ) > 0) + data$h5dapplyInfo$Blockstart
  })
}
