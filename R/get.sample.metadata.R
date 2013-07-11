get.sample.data <- function( filename, name ){
  f = H5Fopen(filename)
  g = H5Gopen(f, name )
  d = H5Dopen(g, "Counts")
  s = H5Dget_space(d)
  dimensions = H5Sget_simple_extent_dims(s)$size
  nsamples = dimensions[ length(dimensions) ]
  if( H5Aexists( g, "SampleNames" ) & H5Aexists( g, "SampleColumns" ) & H5Aexists( g, "SampleTypes" ) & H5Aexists( g, "SamplePatients" )){
    a = H5Aopen( g, "SampleNames" )
    sample_names = H5Aread( a )
    a = H5Aopen( g, "SampleColumns" )
    sample_columns = as.numeric(H5Aread( a )) + 1
    a = H5Aopen( g, "SampleTypes" )
    sample_types = H5Aread( a )
    a = H5Aopen( g, "SamplePatients" )
    sample_patients = H5Aread( a )
    return( data.frame( Sample=sample_names, Column=sample_columns, Patient = sample_patients, Type = sample_types ) )
  }else{
    stop( "Metadata malformed!" )
  }
}
