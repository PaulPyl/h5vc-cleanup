getSampleData <- function( filename, name ){
  f = H5Fopen(filename)
  g = H5Gopen(f, name )
  if( H5Lexists( g, "Counts" ) ){
    d = H5Dopen(g, "Counts")
    s = H5Dget_space(d)
    dimensions = H5Sget_simple_extent_dims(s)$size
    nsamples = dimensions[ length(dimensions) ]
    fixedFields = c( "SampleNames", "SampleColumns", "SampleTypes", "SamplePatients" )
    if(all(sapply( fixedFields, function(field) H5Aexists( g, field ) ))){
      a = H5Aopen( g, "SampleNames" )
      sampleNames = H5Aread( a )
      a = H5Aopen( g, "SampleColumns" )
      sampleColumns = as.numeric(H5Aread( a )) + 1
      a = H5Aopen( g, "SampleTypes" )
      sampleTypes = H5Aread( a )
      a = H5Aopen( g, "SamplePatients" )
      samplePatients = H5Aread( a )
      ret = list( Sample=sampleNames, Column=sampleColumns, Patient = samplePatients, Type = sampleTypes )
      num_attrs = H5Oget_num_attrs(g)
      for(i in seq_len(num_attrs)) {
        A = H5Aopen_by_idx( g, n = i - 1)
        attrname <- H5Aget_name(A)
        if(!(attrname %in% fixedFields)){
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
