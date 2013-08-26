getSampleData <- function( filename, name ){
  f = H5Fopen(filename)
  g = H5Gopen(f, name )
  if( H5Lexists( g, "Counts" ) ){
    d = H5Dopen(g, "Counts")
    s = H5Dget_space(d)
    dimensions = H5Sget_simple_extent_dims(s)$size
    nsamples = dimensions[ length(dimensions) ]
    if( H5Aexists( g, "SampleNames" ) & H5Aexists( g, "SampleColumns" ) & H5Aexists( g, "SampleTypes" ) & H5Aexists( g, "SamplePatients" )){
      a = H5Aopen( g, "SampleNames" )
      sampleNames = H5Aread( a )
      a = H5Aopen( g, "SampleColumns" )
      sampleColumns = as.numeric(H5Aread( a )) + 1
      a = H5Aopen( g, "SampleTypes" )
      sampleTypes = H5Aread( a )
      a = H5Aopen( g, "SamplePatients" )
      samplePatients = H5Aread( a )
      return( data.frame( Sample=sampleNames, Column=sampleColumns, Patient = samplePatients, Type = sampleTypes ) )
    }else{
      stop( "Metadata malformed!" )
    }
  }else{
    stop( "Group does not contain the required dataset 'Counts'" )
  }
}
