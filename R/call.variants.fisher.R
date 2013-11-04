callVariantsPairedFisher <- function( data, sampledata, pValCutoff = 0.5, bases = 5:8 ){
  blocksize = data$h5dapplyInfo$Blockend - data$h5dapplyInfo$Blockstart + 1
  cases = which( sampledata$Type == "Case" )
  controls = which( sampledata$Type == "Control" )
  stopifnot(length(cases)>0, length(controls)>0)
  names(cases) = sampledata$Sample[cases]
  ret = lapply(seq(along=cases), function(i) {
    caseColumn    = sampledata$Column[cases[i]]
    controlColumn = if( "Group" %in% colnames(sampledata) ){
      sampledata$Column[ (sampledata$Group == sampledata$Group[cases[i]]) & (sampledata$Type == "Control") ]
    }else{
      sampledata$Column[ (sampledata$Patient == sampledata$Patient[cases[i]]) & (sampledata$Type == "Control") ]
    }
    if( length(controlColumn) != 1 ){
      msg = paste("Number of 'Control' samples for patient", sampledata$Patient[cases[i]], "is", length(controlColumn) )
      con = textConnection("tmpstr", open="w"); tmpstr=""; sink(con); print(sampledata); sink()
      msg = paste(msg, "'sampledata' is:", paste(tmpstr, collapse="\n"), sep="\n") 
      stop(msg)
    }
    caseCounts      = data$Counts[bases,caseColumn,1,] + data$Counts[bases,caseColumn,2,]
    controlCounts   = data$Counts[bases,controlColumn,1,] + data$Counts[bases,controlColumn,2,]
    caseCoverage    = data$Coverages[caseColumn,1,] + data$Coverages[caseColumn,2,]
    controlCoverage = data$Coverages[controlColumn,1,] + data$Coverages[controlColumn,2,]
    
    pvals = data.frame( Sample = names(cases)[i], Chrom = data$h5dapplyInfo$Group, Pos = seq(length = blocksize) + data$h5dapplyInfo$Blockstart - 1 )
    for( altAllele in 1:4 ){
      pvals[[h5vc::bases[altAllele]]] <- sapply(
        seq(length = blocksize ),
        function(gp) {
          contingencyTable <- matrix(
            c( caseCounts[altAllele,gp], caseCoverage[gp], controlCounts[altAllele,gp], controlCoverage[gp] ),
            nrow = 2
          )
          ft = fisher.test( contingencyTable )
          return( ft$p.value )
        }
      )
    }
    
    result <- melt( pvals, id.vars = c("Sample", "Chrom", "Pos") )
    colnames( result )[4] <- "altAllele"
    colnames( result )[5] <- "pValue"
    
    return( subset(result, pValue <= pValCutoff) )
  })
  return( do.call( rbind, ret ) )
}
