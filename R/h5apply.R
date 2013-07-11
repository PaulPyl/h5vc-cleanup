h5gapply <- function( filename, group, blocksize, range = NULL, FUN = function(x) x, ... ){
  itemlist = h5ls( filename )
  itemlist = itemlist[grep( group, itemlist$group ),]
  datasets = subset( itemlist, group == group & otype == "H5I_DATASET" )
  f = H5Fopen(filename)
  g = H5Gopen(f, group )
  d = H5Dopen(g, "Counts")
  s = H5Dget_space(d)
  dimensions = as.list(H5Sget_simple_extent_dims(s)$size)
  names( dimensions ) = c( "Base", "Strand", "Position", "Sample" )
  datasets$PosDim = sapply( strsplit( datasets$dim, split=" x " ), function(x) which( x == dimensions$Position ) )
  datasets$DimCount = sapply( strsplit( datasets$dim, split=" x " ), length )
  print(datasets)
  if( is.null(range) ){
    range = c( 1, dimensions$Position )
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
    for( i in 1:nrow(datasets) ){
      idx_list = vector( "list", datasets$DimCount[i] )
      idx_list[[ datasets$PosDim[i] ]] = block_start:block_end
      tmp[[ datasets$name[i] ]] = h5read( filename, paste( group, datasets$name[i], sep="/" ), index = idx_list, bit64conversion='bit64' )
    }
    ret[[ paste( block_start, block_end, sep=":" ) ]] = FUN( tmp, ... )
  }
  return( ret )
}

h5dapply <- function( filename, group, name, dim, blocksize, FUN, ... ){
  f = H5Fopen(filename)
  g = H5Gopen(f, group )
  d = H5Dopen(g, name)
  s = H5Dget_space(d)
  dimensions = as.list(H5Sget_simple_extent_dims(s)$size)
  if( dim < 1 || dim > length(dimensions) ){
    stop( "Dimension must match dimensions of requested Dataset" )
    return(NA)
  }
  block_count = as.integer(dimensions[[dim]] / blocksize)
  ret = vector( "list", block_count + 1)
  for( block_id in 0:block_count){
    block_start = max( 1, block_id * blocksize )
    block_end = min( dimensions[[dim]], (block_id + 1)* blocksize - 1 )
    cat( paste( "Processing Block: ", block_start, " - ", block_end, "\n", sep="" ) )
    idx_list = vector( "list", length(dimensions))
    idx_list[[dim]] = block_start:block_end
    ret[[block_id+1]] <- FUN( h5read( filename, paste( group, name, sep="/" ), index = idx_list, bit64conversion='bit64' ), ... )
    }
  return( ret )
}
