getSampleData <- function( filename, name ){
  f = H5Fopen(filename)
  g = H5Gopen(f, name )
  if( H5Lexists( g, "Counts" ) ){
    d = H5Dopen(g, "Counts")
    s = H5Dget_space(d)
    dimensions = H5Sget_simple_extent_dims(s)$size
    nsamples = dimensions[ length(dimensions) ]
    if( H5Aexists( g, "SampleNames" ) & H5Aexists( g, "SampleColumns" ) & H5Aexists( g, "SampleTypes" ) & H5Aexists( g, "SamplePatients" )){
      ret = list()
      num_attrs = H5Oget_num_attrs(g)
      for(i in seq_len(num_attrs)) {
        A = H5Aopen_by_idx( g, n = i - 1)
        attrname <- H5Aget_name(A)
        if (attrname != "dim") {
          ret[[attrname]] = H5Aread(A)
        }
        H5Aclose(A)
      }
      return(as.data.frame(ret))
    }else{
      stop( "Metadata malformed!" )
    }
  }else{
    stop( "Group does not contain the required dataset 'Counts'" )
  }
}
