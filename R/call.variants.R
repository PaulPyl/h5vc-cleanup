vcConfParams <- function(
  minStrandCov = 5,
  maxStrandCov = 200,
  minStrandAltSupport = 2,
  maxStrandAltSupportControl = 0,
  bases = 5:8,
  returnDataPoints = FALSE,
  mmfCutOff = 0){
  return(
    list(
      minStrandCov = minStrandCov,
      maxStrandCov = maxStrandCov,
      minStrandAltSupport = minStrandAltSupport,
      maxStrandAltSupportControl = maxStrandAltSupportControl,
      bases = bases,
      returnDataPoints = returnDataPoints,
      mmfCutOff = mmfCutOff
      )
    )
}

callVariantsPairedSimple <- function( data, sampledata, cl = vcConfParams() ){

  cases = which( sampledata$Type == "Case" )
  controls = which( sampledata$Type == "Control" )
  
  names(cases) <- sampledata$Sample[cases]
  lapply(cases, function(i) {
    case_column    = sampledata$Column[i]
    if( "SampleGroup" %in% colnames(sampledata) ){
      control_column = with(sampledata, Column[ (SampleGroup == SampleGroup[i]) & (Type == "Control") ])
    }else{
      control_column = with(sampledata, Column[ (Patient == Patient[i]) & (Type == "Control") ])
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

  ## Background Error Estimates
  controlCounts = data$Counts[1:4,sampledata$Column[controls],,] + data$Counts[5:8,sampledata$Column[controls],,] + data$Counts[9:12,sampledata$Column[controls],,]
  controlCoverages = data$Coverages[sampledata$Column[controls],,]
  mismatchFrequencies = colSums(colSums( controlCounts )) / colSums(controlCoverages)
  
  names(cases) <- sampledata$Sample[cases]
  ret = lapply(seq(along=cases), function(i) {
    case_column    = sampledata$Column[cases[i]]
    if( "SampleGroup" %in% colnames(sampledata) ){
      control_column = with(sampledata, Column[ (SampleGroup == SampleGroup[cases[i]]) & (Type == "Control") ])
    }else{
      control_column = with(sampledata, Column[ (Patient == Patient[cases[i]]) & (Type == "Control") ])
    }
        
    if( length(control_column) != 1 ){
      msg = paste("Number of 'Control' samples for patient", sampledata$Patient[cases[i]], "is", length(control_column) )
      con = textConnection("tmpstr", open="w"); tmpstr=""; sink(con); print(sampledata); sink()
      msg = paste(msg, "'sampledata' is:", paste(tmpstr, collapse="\n"), sep="\n") 
      stop(msg)
    }
    
    caseCounts      = data$Counts[cl$bases,case_column,,]
    controlCounts   = data$Counts[1:4,control_column,,] + data$Counts[5:8,control_column,,] + data$Counts[9:12,control_column,,] #sum up all mismatches, also the low quality ones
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
      nrow = dim(count_filter)[1], byrow=TRUE ) & count_filter #& mmp > cl$mmfCutOff
    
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
#          refAllele = bases[ data$Reference[gr_pos] + 1 ],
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
          pValueFwd = sapply( seq(along=gr_pos), function( j ) binom.test( caseCounts[idxs[j],1,gr_pos[j]], caseCoverage[1,gr_pos[j]], p = mismatchFrequencies[1,gr_pos[j]] )$p.value ),
          pValueRev = sapply( seq(along=gr_pos), function( j ) binom.test( caseCounts[idxs[j],2,gr_pos[j]], caseCoverage[2,gr_pos[j]], p = mismatchFrequencies[2,gr_pos[j]] )$p.value ),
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

strandedMMFs <- function( data, sampledata ){
  controls = which( sampledata$Type == "Control" )
  controlCounts = data$Counts[5:8,sampledata$Column[controls],,]
  controlCoverages = data$Coverages[sampledata$Column[controls],,]
  mismatchFrequencies = colSums(colSums( controlCounts )) / colSums(controlCoverages)
  return(mismatchFrequencies)
}
