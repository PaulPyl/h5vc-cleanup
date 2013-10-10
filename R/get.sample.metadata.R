getSampleData <- function( filename, group ){
  f = H5Fopen(filename)
  g = H5Gopen(f, group )
  if( H5Lexists( g, "Counts" ) ){
    d = H5Dopen(g, "Counts")
    s = H5Dget_space(d)
    dimensions = H5Sget_simple_extent_dims(s)$size
    nsamples = dimensions[ length(dimensions) ]
    legacyFields = c( "SampleNames"="Sample", "SampleColumns"="Column", "SampleTypes"="Type", "SamplePatients"="Patient" )
    ret = list()
    num_attrs = H5Oget_num_attrs(g)
    for(i in seq_len(num_attrs)) {
      A = H5Aopen_by_idx( g, n = i - 1)
      attrname <- H5Aget_name(A)
      if(attrname %in% names(legacyFields) ){
        ret[[legacyFields[attrname]]] <- H5Aread(A)
      }else{
        ret[[attrname]] <- H5Aread(A)
      }
      H5Aclose(A)
    }
    if( all( legacyFields %in% names(ret)) ){
      ret <- as.data.frame(ret)
      ret$Column = ret$Column + 1 #R counts from 1, Python from 0
      return(ret)
    }else{
      stop( paste( "Metadata is missing essential columns:", paste( setdiff( legacyFields, names(ret) ), collapse="," ) ) )
    }
  }else{
    stop( "Group does not contain the required dataset 'Counts'" )
  }
}
