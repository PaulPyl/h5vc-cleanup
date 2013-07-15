# 'names', 'dims' 'range' need to come after '...' since they can be missing.
h5mdapply <- function( filename, group, blocksize, FUN = function(x) x, ... , names, dims, range) {
  itemlist = h5ls( filename )
  itemlist = itemlist[grep( group, itemlist$group ), ]
  datasets = subset( itemlist, group == group & otype == "H5I_DATASET" )
  if(nrow(datasets)==0)
      stop(sprintf("No datasets match the specified value of 'group': %s.", paste(group, collapse=", ")))

  if(!missing(names)) {
    if(!all(names %in% datasets$name))
      warning("Not all datasets specified in the 'names' argument are present in the file, your function calls might fail!")
    datasets = subset( datasets, name %in% names )
    name_order = sapply( names, function(name) which( datasets$name == name ) ) ## to do: use 'match'
    datasets = datasets[ name_order, ]
  }
  
  f = H5Fopen(filename)  ## to do: should these also be closed in the end?
  g = H5Gopen(f, group )
  d = H5Dopen(g, "Counts")
  s = H5Dget_space(d)
  dimensions = as.list(H5Sget_simple_extent_dims(s)$size)
  base::names( dimensions ) = c( "Base", "Strand", "Position", "Sample" )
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
  ret = vector(mode="list", length=retsize)
  base::names(ret) = paste( blockstart, blockend, sep=":" )
  
  ## to do: replace for-loop by a parallelizable apply 
  for( b in seq(along=ret) ) {
    cat( "Processing Block #", b, ": ", base::names(ret)[b], "\n", sep="") ## to do: remove this needless verbosity or make it non-default
    vec = vector(mode="list", length=nrow(datasets))
    names(vec) = datasets$name 
    for( i in seq_len(nrow(datasets)) ){
      idx_list = vector(mode="list", length=datasets$DimCount[i] )
      idx_list[[ datasets$PosDim[i] ]] = blockstart[b]:blockend[b]
      vec[[i]] = h5read( filename, paste( group, datasets$name[i], sep="/" ), index = idx_list, bit64conversion='bit64' )
    }
    ret[[b]] = FUN(vec, ... )
  }
  return( ret )
}

h5dapply <- function( filename, group, name, dim, blocksize, range = NULL, FUN = function(x, ...) x, ... ){
  f = H5Fopen(filename)
  g = H5Gopen(f, group )
  d = H5Dopen(g, name)
  s = H5Dget_space(d)
  dimensions = as.list(H5Sget_simple_extent_dims(s)$size)
  if( dim < 1 || dim > length(dimensions) ){
    stop( "Dimension must match dimensions of requested Dataset" )
    return(NA)
  }
  if( is.null(range) ){
    range = c( 1, dimensions[[dim]] )
  }
  if( range[2] - range[1] < blocksize ){
    blocksize = range[2] - range[1]
  }
  retsize = as.integer( (range[2] - range[1]) / blocksize)
  ret = list()
  for( block_id in 0:( retsize - 1) ){
    block_start = max( range[1], range[1] + block_id * blocksize)
    block_end = min( range[2], range[1] + (block_id + 1)* blocksize - 1 )
    cat( paste( "Processing Block: ", block_start, " - ", block_end, "\n", sep="" ) )
    tmp=list()
    idx_list = vector( "list", length(dimensions))
    idx_list[[dim]] = block_start:block_end
    ret[[block_id+1]] <- FUN( h5read( filename, paste( group, name, sep="/" ), index = idx_list, bit64conversion='bit64' ), ... )
  }
  return( ret )
}
