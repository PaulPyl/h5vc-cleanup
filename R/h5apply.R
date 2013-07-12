h5mdapply <- function( filename, group, blocksize, names = NULL, dims = NULL, range = NULL, FUN = function(x) x, ... ){
  itemlist = h5ls( filename )
  itemlist = itemlist[grep( group, itemlist$group ),]
  datasets = subset( itemlist, group == group & otype == "H5I_DATASET" )
  if(!is.null(names)){
    datasets = subset( datasets, name %in% names )
    name_order = sapply( names, function(name) which( datasets$name == name ) )
    datasets = datasets[ name_order, ]
    if( length( names ) < nrow(datasets) ){
      warning("Not all datasets specified in 'names' attribute are present in the file, your function calls might fail!")
    }
  }
  f = H5Fopen(filename)
  g = H5Gopen(f, group )
  d = H5Dopen(g, "Counts")
  s = H5Dget_space(d)
  dimensions = as.list(H5Sget_simple_extent_dims(s)$size)
  names( dimensions ) = c( "Base", "Strand", "Position", "Sample" )
  datasets$DimCount = sapply( strsplit( datasets$dim, split=" x " ), length )
  if( is.null(dims) ){
    datasets$PosDim = sapply( strsplit( datasets$dim, split=" x " ), function(x) which( x == dimensions$Position ) )
  }else{
    if(is.null(names)){
      warning("dims was specified but names was not, you have no guarantee of the order of datasets matching hte order of dimensions specified. Use at your own risk!")
    }
    datasets$PosDim = dims
    if( sum( dims <= datasets$DimCount & dims >= 1) < nrow(datasets) ) {
      stop( "The specified dimensions do not match the structure of the data" )
      return(NA)
    }
  }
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

h5dapply <- function( filename, group, name, dim, blocksize, range = NULL, FUN = function(x) x, ... ){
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
