library("BSgenome.Hsapiens.UCSC.hg19")
library("gregmisc")

bases = c("A", "C", "G", "T")
rc_bases = c("T", "G", "C", "A")
names(rc_bases) = bases

allowedEvents = c("A>C", "A>G", "A>T", "C>G", "C>T", "G>T")
revcompEvents = c("T>G", "T>C", "T>A", "G>C", "G>A", "C>A")
eventMap = c( allowedEvents, allowedEvents )
names(eventMap) = c( allowedEvents, revcompEvents )

mutationSpectrum <- function( data, sampledata ){
  counts = data$Counts
  ref = data$Reference
  ret = matrix(
    rep(0, 6*nrow(sampledata)), #one row per sample
    ncol = 6, #six possible mutation states
    dimnames = list( sampledata$Sample, allowedEvents ) # rownames are sample ids, colnames are mutations
    )
  for( i in 1:nrow( sampledata ) ){
    tmp = counts[5:8,sampledata$Column[i],,] #only central seq-cycle bin
    tmp = tmp[,1,] + tmp[,2,]
    for( j in 1:ncol(tmp)){
      if(sum(tmp[,j]) > 0){
        ltzero = which(tmp[,j]>0)
        events = eventMap[ paste( bases[ltzero], bases[ref[j]+1], sep=">" ) ]
        ret[ i, events ] = ret[ i, events ] + tmp[ltzero,j]
      }
    }
  }
  return(ret)
}

rc <- function(b){
  rc_bases[b]
}

trinuc_counts <- function( data, sampledata, genome, chrom ){
  offset = data$h5dapplyInfo$Blockstart
  counts = data$Counts
  reference = data$Reference
  ret = as.data.frame(permutations(4,4,bases, repeats.allowed=TRUE))
  #colnames(ret) <- c("Prefix","Ref","Alt","Suffix")
  colnames(ret) = c("pre", "ref", "alt", "suf")
  ret = subset(ret, ref != alt)
  ret$eventID = with(ret, paste(pre,ref,alt,suf, sep=""))
  varpos = callVariants( data, sampledata, vcConfParams(minStrandCov=2,minStrandAltSupport=1))
  for( i in 1:nrow(sampledata) ){
    sample_id = sampledata$Sample[i]
    if( !(sample_id %in% names(varpos)) ){
      next
    }
    sample_col = sampledata$Column[i]
    ret[[sample_id]] <- 0
    positions = varpos[[sample_id]]
    foo = counts[5:8,sample_col,,positions]
    foo[,1,] = foo[,1,] + foo[,2,]
    foo[,2,] = matrix( rep(positions, each = 4), nrow=4, byrow = FALSE  )
    
    df = data.frame(
      alt = which(foo[,1,] > 0) %% 4,
      ref = bases[foo[,2,][which(foo[,1,] > 0)]+1],
      cnt = foo[,1,][which(foo[,1,] > 0)],
      pos = rep( seq <- along(bar), colSums(foo[,1,] > 0) )
      )

    df$alt[df$alt == 0] <- 4
    df$alt = bases[df$alt]
    df$BSTrio <- as.character(getSeq( genome, chrom, which(reference != -1)[df$pos] + offset - 2, which(reference != -1)[df$pos] + offset ))
    df$pre = substr(df$BSTrio, 1, 1)
    df$suf = substr(df$BSTrio, 3, 3)
    pdf = melt(df, id.vars=c("pre", "ref", "alt", "suf"), measure.vars= c("cnt"))
    pdf$eventID = with(pdf, paste(pre,ref,alt,suf, sep=""))
    for( i in 1:nrow(pdf) ){
      ret[[sample <- id]][ret$eventID == pdf$eventID[i]] = ret[[sample <- id]][ret$eventID == pdf$eventID[i]] + pdf$value[i]
    }
    print(paste(sample_id, "processed!"))
  }
  return(ret)
}

## tnc = trinuc_counts( data[[1]], offset, sampledata, Hsapiens, "chr22" )

## pd = subset( melt( tnc ), Ref != Alt )
## names(pd)[5] = "Sample"
## names(pd)[6] = "count"
## pd$MutType = with( pd, paste( Ref, Alt, sep = ">" ) )
## pd = subset( pd, MutType %in% allowedEvents)
## ggplot(pd) + geom_tile( aes(x = Suffix, y = Prefix, fill = count  ) + facet_grid( Sample ~ MutType ) + scale_fill_gradient( low = "red", high = "orange" )
