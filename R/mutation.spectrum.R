allowed_events = c("A>C", "A>G", "A>T", "C>G", "C>T", "G>T")
revcomp_events = c("T>G", "T>C", "T>A", "G>C", "G>A", "C>A")
event_map = c( allowed_events, allowed_events )
names(event_map) = c( allowed_events, revcomp_events )

mutation.spectrum <- function( data, metadata ){
  counts = data$Counts
  ref = data$Reference
  ret = matrix(
    rep(0, 6*nrow(metadata)), #one row per sample
    ncol = 6, #six possible mutation states
    dimnames = list( metadata$Sample, allowed_events ) # rownames are sample ids, colnames are mutations
    )
  for( i in 1:nrow( metadata ) ){
    tmp = counts[5:8,,,metadata$Column[i]] #only central seq-cycle bin
    tmp = tmp[,1,] + tmp[,2,]
    for( j in 1:ncol(tmp)){
      if(sum(tmp[,j]) > 0){
        ltzero = which(tmp[,j]>0)
        events = event_map[ paste( bases[ltzero], bases[ref[j]+1], sep=">" ) ]
        ret[ i, events ] = ret[ i, events ] + tmp[ltzero,j]
      }
    }
  }
  return(ret)
}


#example usage:

#mutspec = h5gapply( "WAS5.22.repacked.hfs5", "/MergedTally/22", 100, mutation.spectrum, get.sample.metadata("WAS5.22.repacked.hfs5", "/MergedTally/22") )

#mutspec = Reduce( function(x,y) x + y, mutspec )

#total_alt_count <- h5dapply( "2013-07-08.WAS5.22.40M.50M.merged.tally.repacked.hfs5", "MergedTally/22", "Counts", 3, 1000000, sum )
