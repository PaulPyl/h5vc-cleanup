applyTallies <- function( bamfiles, chrom, start, stop, q=25, ncycles = 0, max.depth=1000000, prepForHDF5 = TRUE, reference = NULL, stratifyDeletions = FALSE, BPPARAM = NULL ){
  if(is.null(BPPARAM)){
    tmp = lapply( bamfiles, function(fn){
      tallyBAM( fn, chrom, start, stop, q, ncycles, max.depth )
    })
  }else{
    tmp = bplapply( bamfiles, function(fn){
      tallyBAM( fn, chrom, start, stop, q, ncycles, max.depth )
    }, BPPARAM = BPPARAM)
  }
  if( prepForHDF5 ){
    if(is.null(BPPARAM)){
      tmp <- lapply(tmp, prepareForHDF5, reference = reference, stratifyDeletions = stratifyDeletions)
    }else{
      tmp <- bplapply(tmp, prepareForHDF5, reference = reference, stratifyDeletions = stratifyDeletions, BPPARAM = BPPARAM)
    }
    ret = list()
    l <- lapply( tmp, function(x) x$Counts)
    l$along = 1.5
    ret$Counts <- do.call( abind, l )
    l <- lapply( tmp, function(x) x$Coverages)
    l$along = 0
    ret$Coverages <- do.call( abind, l )
    l <- lapply( tmp, function(x) x$Deletions)
    l$along = ifelse(stratifyDeletions, 1.5, 0)
    ret$Deletions <- do.call( abind, l  )
    ret$Reference <- tmp[[1]]$Reference
    return(ret)
  }else{
    return(tmp)
  }
}