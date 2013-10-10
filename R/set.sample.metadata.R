setSampleData <- function( filename, group, sampleData ){
  f = H5Fopen(filename)
  g = H5Gopen(f, group)
  for( column in colnames(sampleData) ){
    h5writeAttribute( attr = sampleData[[column]], h5obj = g, name = column )
  }
  H5Gclose(g)
  H5Fclose(f)
}
