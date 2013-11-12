callVariantsPairedFisher <- function( data, sampledata, pValCutOff = 0.05, minCoverage = 15 ){
  blocksize <- data$h5dapplyInfo$Blockend - data$h5dapplyInfo$Blockstart + 1
  cases <- which( sampledata$Type == "Case" )
  controls <- which( sampledata$Type == "Control" )
  stopifnot(length(cases)>0, length(controls)>0)
  names(cases) <- sampledata$Sample[cases]
  ret <- lapply(seq(along=cases), function(i) {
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
    caseCounts      <- apply(data$Counts[,caseColumn,,], c(1,3), sum)
    caseCounts      <- caseCounts[1:4,] + caseCounts[5:8,] + caseCounts[9:12,]
    controlCounts   <- apply(data$Counts[,controlColumn,,], c(1,3), sum)
    controlCounts   <- controlCounts[1:4,] + controlCounts[5:8,] + controlCounts[9:12,]
    caseCoverage    <- data$Coverages[caseColumn,1,] + data$Coverages[caseColumn,2,]
    controlCoverage <- data$Coverages[controlColumn,1,] + data$Coverages[controlColumn,2,]
    refs <- data$Reference
    refs[refs == -1] = 4
    refs <- c( h5vc::bases, "N" )[refs + 1]
    template <- data.frame(
      Sample = names(cases)[i],
      Chrom = strsplit(data$h5dapplyInfo$Group, split="/")[[1]][3],
      Start = seq(length = blocksize) + data$h5dapplyInfo$Blockstart - 1,
      End = seq(length = blocksize) + data$h5dapplyInfo$Blockstart - 1,
      refAllele = refs
      )
    pvals <- lapply( 1:4, function(altAllele){
      tmp <- template
      tmp$altAllele <- h5vc::bases[altAllele]
      tmp$caseCount <- caseCounts[altAllele,]
      tmp$caseCoverage <- caseCoverage
      tmp$controlCount <- controlCounts[altAllele,]
      tmp$controlCoverage <- controlCoverage
      tmp$pValue <- sapply(
        seq(length = blocksize ),
        function(gp) {
          contingencyTable <- matrix(
            c( caseCounts[altAllele,gp], caseCoverage[gp], controlCounts[altAllele,gp], controlCoverage[gp] ),
            nrow = 2
          )
          ft = fisher.test( contingencyTable )
          return( ft$p.value )
        })
      subset(tmp, pValue <= pValCutOff & caseCoverage >= minCoverage & controlCoverage >= minCoverage )
      }
    )
    
    return( do.call(rbind, pvals) )
  })
  return( do.call( rbind, ret ) )
}
