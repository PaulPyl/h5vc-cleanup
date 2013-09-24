# We should add a functionality to subset on the samples to be prepared for really large cohorts, question is how specific to the tally file format this can be
# 'names', 'dims' 'range' need to come after '...' since they can be missing.
h5dapply <- function( filename, group, blocksize, FUN = function(x) x, ... , names, dims, range, verbose = FALSE) {
  itemlist = h5ls( filename )
  itemlist = itemlist[grep( group, itemlist$group ), ]
  datasets = itemlist[ itemlist$group == group & itemlist$otype == "H5I_DATASET", ]
  if(nrow(datasets)==0)
      stop(sprintf("No datasets match the specified value of 'group': %s.", paste(group, collapse=", ")))

  if(!missing(names)) {
    if(!all(names %in% datasets$name))
      warning("Not all datasets specified in the 'names' argument are present in the file, your function calls might fail!")
    datasets = datasets[ datasets$name %in% names, ]
    name_order = sapply( names, function(name) which( datasets$name == name ) ) ## to do: use 'match'
    datasets = datasets[ name_order, ]
  }
  
  f = H5Fopen(filename)
  g = H5Gopen(f, group )
  d = H5Dopen(g, "Counts")
  s = H5Dget_space(d)
  dimensions = as.list(H5Sget_simple_extent_dims(s)$size)
  base::names( dimensions ) = c( "Base", "Sample", "Strand", "Position" )
  datasets$DimCount = sapply( strsplit( datasets$dim, split=" x " ), length )
  
  if( missing(dims) ){
    datasets$PosDim = sapply( strsplit( datasets$dim, split=" x " ), function(x) which( x == dimensions$Position ) )
  } else {
    if(missing(names))
      stop("If argument 'dims' is specified, argument 'names' must be provided, too, to avoid ambiguous results.")
    datasets$PosDim = dims
    if( sum( dims <= datasets$DimCount & dims >= 1) < nrow(datasets) ) 
      stop( "The specified dimensions 'dims' do not match the structure of the data" )
  } # else
  
  if(missing(range)) {
    range = c( 1, dimensions$Position )
  } else {
    stopifnot(is.numeric(range), length(range)==2, diff(range)>0)
  }
  
  blocksize  = min(blocksize, diff(range))
  retsize    = ceiling(diff(range)/blocksize)
  blockstart = seq( range[1], by = blocksize, length = retsize)
  blockend   = blockstart + blocksize - 1
  blockend[length(blockend)] = min(blockend[length(blockend)], range[2])
  stopifnot(all(blockstart>=range[1], blockend>=range[1], blockstart<=range[2], blockend<=range[2])) ## silly check, remove once code is stable

  blocks = paste( blockstart, blockend, sep=":" )
  ret = lapply(
    seq(along=blocks),
    function( b ){
      if(verbose)
        message( "Processing Block #", b, ": ", blocks[b], "\n", sep="")
      vec = vector(mode="list", length=nrow(datasets))
      names(vec) = datasets$name 
      for( i in seq_len(nrow(datasets)) ){
        idx_list = vector(mode="list", length=datasets$DimCount[i] )
        idx_list[[ datasets$PosDim[i] ]] = blockstart[b]:blockend[b]
        vec[[i]] = h5read( filename, paste( group, datasets$name[i], sep="/" ), index = idx_list, bit64conversion='bit64' )
      }
      vec$h5dapplyInfo <- list( Blockstart = blockstart[b], Blockend = blockend[b], Datasets = datasets, Group = group )
      FUN(vec, ... )
    }
    )
  base::names(ret) = blocks
  H5Fclose(f)
  return( ret )
}
