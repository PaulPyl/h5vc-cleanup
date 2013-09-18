vcConfParams <- function(
  minStrandCov = 5,
  maxStrandCov = 200,
  minStrandAltSupport = 2,
  maxStrandAltSupportControl = 0,
  minStrandDelSupport = 2,
  maxStrandDelSupportControl = 0,
  minStrandCovControl = 5,
  maxStrandCovControl = 200,
  bases = 5:8,
  returnDataPoints = FALSE
  ){
  return(
    list(
      minStrandCov = minStrandCov,
      maxStrandCov = maxStrandCov,
      minStrandAltSupport = minStrandAltSupport,
      maxStrandAltSupportControl = maxStrandAltSupportControl,
      minStrandDelSupport = minStrandDelSupport,
      maxStrandDelSupportControl = maxStrandDelSupportControl,
      minStrandCovControl = minStrandCovControl,
      maxStrandCovControl = maxStrandCovControl,
      bases = bases,
      returnDataPoints = returnDataPoints
      )
    )
}

callVariantsPairedSimple <- function( data, sampledata, cl = vcConfParams() ){

  cases = which( sampledata$Type == "Case" )
  controls = which( sampledata$Type == "Control" )
  
  names(cases) <- sampledata$Sample[cases]
  lapply(cases, function(i) {
    case_column    = sampledata$Column[i]
    control_column = if( "Group" %in% colnames(sampledata) ){
      sampledata$Column[ (sampledata$Group == sampledata$Group[cases[i]]) & (sampledata$Type == "Control") ]
    }else{
      sampledata$Column[ (sampledata$Patient == sampledata$Patient[cases[i]]) & (sampledata$Type == "Control") ]
    }
        
    if( length(control_column) != 1 ){
      msg = paste("Number of 'Control' samples for patient", sampledata$Patient[i], "is", length(control_column) )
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
                  caseCoverage[2,] <= cl$maxStrandCov &
                  controlCoverage[1,] >= cl$minStrandCov &
                  controlCoverage[1,] <= cl$maxStrandCov &
                  controlCoverage[2,] >= cl$minStrandCov &
                  controlCoverage[2,] <= cl$maxStrandCov)
      
    count_filter = (caseCounts[,1,] >= cl$minStrandAltSupport &
                    caseCounts[,2,] >= cl$minStrandAltSupport &
                    controlCounts[,1,] <= cl$maxStrandAltSupportControl &
                    controlCounts[,2,] <= cl$maxStrandAltSupportControl)
      
    combined_filter = matrix(
      rep( cov_filter, dim(count_filter)[1] ),
      nrow = dim(count_filter)[1], byrow=TRUE ) & count_filter
    
    varpos = which(colSums( combined_filter ) > 0)
    if( cl$returnDataPoints ){
      return( list(
        Positions = varpos + data$h5dapplyInfo$Blockstart,
        caseCounts = caseCounts[,,varpos],
        caseCoverage = caseCoverage[,varpos],
        controlCounts = controlCounts[,,varpos],
        controlCoverage = controlCoverage[,varpos]
        ) )
    }else{
      return( varpos + data$h5dapplyInfo$Blockstart )
    }
  })
}

callVariantsPairedFancy <- function( data, sampledata, cl = vcConfParams() ){

  cases = which( sampledata$Type == "Case" )
  controls = which( sampledata$Type == "Control" )
  stopifnot(length(cases)>0, length(controls)>0)
  
  ## Background Error Estimates
  cc = sampledata$Column[controls]
  controlCounts = data$Counts[1:4,cc,,] + data$Counts[5:8,cc,,] + data$Counts[9:12,cc,,]
  controlCoverages = data$Coverages[cc,,]
  mismatchFrequencies = colSums(colSums( controlCounts )) / colSums(controlCoverages)
  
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
    
    caseCounts      = data$Counts[cl$bases,caseColumn,,]
    ## sum up all mismatches, also the low quality ones
    controlCounts   = data$Counts[1:4,controlColumn,,] + data$Counts[5:8,controlColumn,,] + data$Counts[9:12,controlColumn,,] 
    caseCoverage    = data$Coverages[caseColumn,,]
    controlCoverage = data$Coverages[controlColumn,,]
        
    cov_filter = (caseCoverage[1,] >= cl$minStrandCov &
                  caseCoverage[1,] <= cl$maxStrandCov &
                  caseCoverage[2,] >= cl$minStrandCov &
                  caseCoverage[2,] <= cl$maxStrandCov &
                  controlCoverage[1,] >= cl$minStrandCov &
                  controlCoverage[1,] <= cl$maxStrandCov &
                  controlCoverage[2,] >= cl$minStrandCov &
                  controlCoverage[2,] <= cl$maxStrandCov)
      
    count_filter = (caseCounts[,1,] >= cl$minStrandAltSupport &
                    caseCounts[,2,] >= cl$minStrandAltSupport &
                    controlCounts[,1,] <= cl$maxStrandAltSupportControl &
                    controlCounts[,2,] <= cl$maxStrandAltSupportControl)
      
    combined_filter = matrix(
      rep( cov_filter, dim(count_filter)[1] ),
      nrow = dim(count_filter)[1], byrow=TRUE ) & count_filter
    
    varpos = which(colSums( combined_filter ) > 0)
    if( cl$returnDataPoints ){
      if( length(varpos) > 0 ){
        idxs = lapply( varpos, function(j) which(combined_filter[,j]) )
        alt_alleles = lapply(idxs, function(j) bases[j])
        gr_pos = unlist(sapply( seq( along = idxs ), function( j ) rep(varpos[j], length(idxs[[j]]))))
        idxs = unlist(idxs)
        gr_aa = unlist(alt_alleles)
        gr_mmf_case = sapply( seq(along = gr_pos), function( j ) caseCounts[idxs[j],1,gr_pos[j]] )
        gr_mmr_case = sapply( seq(along = gr_pos), function( j ) caseCounts[idxs[j],2,gr_pos[j]] )
        gr_cf_case  = sapply( seq(along = gr_pos), function( j ) caseCoverage[1,gr_pos[j]] )
        gr_cr_case  = sapply( seq(along = gr_pos), function( j ) caseCoverage[2,gr_pos[j]] )
        gr_mmf_cont = sapply( seq(along = gr_pos), function( j ) controlCounts[idxs[j],1,gr_pos[j]] )
        gr_mmr_cont = sapply( seq(along = gr_pos), function( j ) controlCounts[idxs[j],2,gr_pos[j]] )
        gr_cf_cont  = sapply( seq(along = gr_pos), function( j ) controlCoverage[1,gr_pos[j]] )
        gr_cr_cont  = sapply( seq(along = gr_pos), function( j ) controlCoverage[2,gr_pos[j]] )
        ret = GRanges(
          strsplit( data$h5dapplyInfo$Group, split="/")[[1]][3],
          ranges = IRanges(
            start = as.vector(gr_pos + data$h5dapplyInfo$Blockstart - 1),
            width = 1
            ),
          altAllele = gr_aa,
          refAllele = bases[ data$Reference[gr_pos] + 1 ],
          caseCountFwd = gr_mmf_case,
          caseCountRev = gr_mmr_case,
          caseCoverageFwd = gr_cf_case,
          caseCoverageRev = gr_cr_case,
          controlCountFwd = gr_mmf_cont,
          controlCountRev = gr_mmr_cont,
          controlCoverageFwd = gr_cf_cont,
          controlCoverageRev = gr_cr_cont,
          mismatchFrequencyFwd = mismatchFrequencies[1, gr_pos],
          mismatchFrequencyRev = mismatchFrequencies[2, gr_pos],
          pValueFwd = sapply( seq(along=gr_pos), function( j ) binom.test( caseCounts[idxs[j],1,gr_pos[j]], caseCoverage[1,gr_pos[j]], p = mismatchFrequencies[1,gr_pos[j]], alternative = "greater" )$p.value ),
          pValueRev = sapply( seq(along=gr_pos), function( j ) binom.test( caseCounts[idxs[j],2,gr_pos[j]], caseCoverage[2,gr_pos[j]], p = mismatchFrequencies[2,gr_pos[j]], alternative = "greater" )$p.value ),
          caseSample = names(cases)[i]
          )
        return(ret)
      }else{
        return( NULL )
      }
    }else{
      return( varpos + data$h5dapplyInfo$Blockstart )
    }
  })
}

callDeletionsPaired <- function( data, sampledata, cl = vcConfParams() ){
  
  cases = which( sampledata$Type == "Case" )
  controls = which( sampledata$Type == "Control" )
  stopifnot(length(cases)>0, length(controls)>0)
  
  ## Background Error Estimates
  cc = sampledata$Column[controls]
  controlDeletions = data$Deletions[cc,,]
  controlCoverages = data$Coverages[cc,,]
  deletionFrequencies = colSums(controlDeletions) / ( colSums(controlCoverages) + colSums(controlDeletions) )
  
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
    
    caseDeletions    = data$Deletions[caseColumn,,]
    controlDeletions = data$Deletions[controlColumn,,]
    caseCoverage     = data$Coverages[caseColumn,,]
    controlCoverage  = data$Coverages[controlColumn,,]
    
    cov_filter = (caseCoverage[1,] >= cl$minStrandCov &
                    caseCoverage[1,] <= cl$maxStrandCov &
                    caseCoverage[2,] >= cl$minStrandCov &
                    caseCoverage[2,] <= cl$maxStrandCov &
                    controlCoverage[1,] >= cl$minStrandCovControl &
                    controlCoverage[1,] <= cl$maxStrandCovControl &
                    controlCoverage[2,] >= cl$minStrandCovControl &
                    controlCoverage[2,] <= cl$maxStrandCovControl)
    
    deletions_filter = (caseDeletions[1,] >= cl$minStrandDelSupport &
                      caseDeletions[2,] >= cl$minStrandDelSupport &
                      controlDeletions[1,] <= cl$maxStrandDelSupportControl &
                      controlDeletions[2,] <= cl$maxStrandDelSupportControl)
    
    combined_filter = cov_filter & deletions_filter
    delpos = which(combined_filter)
    if( length(delpos) > 0 ){
      if( cl$returnDataPoints ){
        tmp = data.frame(
          Chrom = strsplit( data$h5dapplyInfo$Group, split="/")[[1]][3],
          Position = delpos + data$h5dapplyInfo$Blockstart - 1,
          Sample = names(cases)[i],
          caseDelSupportFwd = sapply( delpos, function(j) caseDeletions[1,j]),
          caseDelSupportRev = sapply( delpos, function(j) caseDeletions[2,j]),
          controlDelSupportFwd = sapply( delpos, function(j) controlDeletions[1,j]),
          controlDelSupportRev = sapply( delpos, function(j) controlDeletions[2,j]),
          caseCoverageFwd = sapply( delpos, function(j) caseCoverage[1,j]),
          caseCoverageRev = sapply( delpos, function(j) caseCoverage[2,j]),
          controlCoverageFwd = sapply( delpos, function(j) controlCoverage[1,j]),
          controlCoverageRev = sapply( delpos, function(j) controlCoverage[2,j]),
          deletionFrequencyFwd = deletionFrequencies[1, delpos],
          deletionFrequencyRev = deletionFrequencies[2, delpos],
          pValueFwd = sapply( delpos, function( j ) binom.test( caseDeletions[1,j], caseCoverage[1,j] + caseDeletions[1,j], p = deletionFrequencies[1,j], alternative = "greater" )$p.value ),
          pValueRev = sapply( delpos, function( j ) binom.test( caseDeletions[2,j], caseCoverage[2,j] + caseDeletions[2,j], p = deletionFrequencies[2,j], alternative = "greater" )$p.value )
          )
        return(tmp)
      }else{
        return( delpos + data$h5dapplyInfo$Blockstart )
      }
    }else{
      return( NULL )
    }
  })
  return( do.call( rbind, ret ) )
}


strandedMMFs <- function( data, sampledata ){
  controls = which( sampledata$Type == "Control" )
  controlCounts = data$Counts[5:8,sampledata$Column[controls],,]
  controlCoverages = data$Coverages[sampledata$Column[controls],,]
  mismatchFrequencies = colSums(colSums( controlCounts )) / colSums(controlCoverages)
  return(mismatchFrequencies)
}
