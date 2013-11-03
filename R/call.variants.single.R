callVariantsSingle <- function( data, sampledata, samples = sampledata$Sample, bases = 5:8, errorRate = 0.001, variantRate = 0.2, minSupport = 5, confidence = 0.9 ){
  blocksize = data$h5dapplyInfo$Blockend - data$h5dapplyInfo$Blockstart + 1
  samples = which( sampledata$Sample %in% samples )
  names(samples) = sampledata$Sample[samples]
  ret = lapply(seq(along=samples), function(i) {
    sampleColumn    = sampledata$Column[samples[i]]
    sampleCounts      = data$Counts[bases,sampleColumn,1,] + data$Counts[bases,sampleColumn,2,]
    sampleCoverage    = data$Coverages[sampleColumn,1,] + data$Coverages[sampleColumn,2,]
    pvals = data.frame( Sample = names(samples)[i], Chrom = data$h5dapplyInfo$Group, Pos = seq(length = blocksize) + data$h5dapplyInfo$Blockstart - 1 )    
    for( altAllele in 1:4 ){
      pvals[[h5vc::bases[altAllele]]] <- sapply(
        seq(length = blocksize ),
        function(gp) {
          logodds <- log2( pbinom( sampleCounts[altAllele,gp], sampleCoverage[gp], variantRate, lower.tail = FALSE ) / pbinom( sampleCounts[altAllele,gp], sampleCoverage[gp], errorRate, lower.tail = FALSE ) )
          if( sampleCounts[altAllele,gp] >= minSupport ){
            return( logodds )
          }else{
            return( -Inf )
          }
        }
      )
    }
    browser()
    result <- melt( pvals, id.vars = c("Sample", "Chrom", "Pos") )
    colnames( result )[4] <- "altAllele"
    colnames( result )[5] <- "logOdds"
    
    return( subset(result, logOdds >= log2( confidence / (1 - confidence) ) ) )
  })
  return( do.call( rbind, ret ) )
}
