callVariantsSingle <- function( data, sampledata, samples = sampledata$Sample, errorRate = 0.001, minSupport = 2, minAF = 0.05 ){
  blocksize = data$h5dapplyInfo$Blockend - data$h5dapplyInfo$Blockstart + 1
  samples = which( sampledata$Sample %in% samples )
  names(samples) = sampledata$Sample[samples]
  ret = lapply(seq(along=samples), function(i) {
    sampleColumn <- sampledata$Column[samples[i]]
    sampleCounts <- data$Counts[1:4,sampleColumn,,] + data$Counts[5:8,sampleColumn,,] + data$Counts[9:12,sampleColumn,,]
    rownames(sampleCounts) <- h5vc::bases
    sampleCoverage <- data$Coverages[sampleColumn,,]
    
    template <- data.frame( Sample = names(samples)[i], Chrom = data$h5dapplyInfo$Group, Pos = seq(length = blocksize) )
    pvals <- lapply( 1:4, function( altAllele ){
      tmp <- template
      tmp$altAllele <- h5vc::bases[altAllele]
      tmp$CovFwd <- sampleCoverage[1,]
      tmp$SupFwd <- sampleCounts[altAllele,1,]
      tmp$AF_Fwd <- tmp$SupFwd / tmp$CovFwd
      tmp$CovRev <- sampleCoverage[2,]
      tmp$SupRev <- sampleCounts[altAllele,2,]
      tmp$AF_Rev <- tmp$SupRev / tmp$CovRev
      tmp$Coverage <- tmp$CovFwd + tmp$CovRev
      tmp$Support <- tmp$SupFwd + tmp$SupRev
      tmp$AF <- tmp$Support / tmp$Coverage
      tmp <- subset( tmp, Support >= minSupport & AF >= minAF )
      if(nrow(tmp) == 0){
        return(NULL)
      }else{
        binom.test.safe <- function( x, n, p ){
          if(n > 0){
            return( binom.test( x, n, p )$p.value )
          }else{
            return( NaN )
          }
        }
        tmp$pErrorFwd <- sapply( seq( length = nrow(tmp) ), function(i) binom.test.safe( tmp$SupFwd[i], tmp$CovFwd[i], errorRate ))
        tmp$pErrorRev <- sapply( seq( length = nrow(tmp) ), function(i) binom.test.safe( tmp$SupRev[i], tmp$CovRev[i], errorRate ))
        tmp$pError <- sapply( seq( length = nrow(tmp) ), function(i) binom.test.safe( tmp$Support[i], tmp$Coverage[i], errorRate ))
        #Strand bias
        tmp$pStrandFwd <- sapply( seq( length = nrow(tmp) ), function(i) binom.test.safe( tmp$SupFwd[i], tmp$CovFwd[i], tmp$Support[i] / tmp$Coverage[i]))
        tmp$pStrandRev <- sapply( seq( length = nrow(tmp) ), function(i) binom.test.safe( tmp$SupRev[i], tmp$CovRev[i], tmp$Support[i] / tmp$Coverage[i]))
        return( tmp )
      }
    } )
    
    pvals <- do.call( rbind, pvals )
    if( is.null(pvals) ){
      return(NULL)
    }
    if( nrow(pvals) > 0 ){
      pvals$Pos <- pvals$Pos + data$h5dapplyInfo$Blockstart - 1
      return( pvals )  
    }else{
      return( NULL ) 
    }
  })
  return( do.call( rbind, ret ) )
}
