vc.conf.params <- function(
  min_strand_cov = 5,
  max_strand_cov = 200,
  min_strand_alt_support = 2,
  max_strand_alt_support_control = 0,
  bases = 5:8 ){
  return(
    list(
      min_strand_cov = min_strand_cov,
      max_strand_cov = max_strand_cov,
      min_strand_alt_support = min_strand_alt_support,
      max_strand_alt_support_control = max_strand_alt_support_control,
      bases = bases
      )
    )
}

call.variants <- function( data, metadata, cl = vc.conf.params() ){
  coverage = data$Coverage
  counts = data$Counts
  ret = list()
  for( i in which( metadata$Type == "Case" ) ){
    case_column = metadata$Column[i]
    control_column = metadata$Column[ metadata$Patient == metadata$Patient[i] & metadata$Type == "Control" ]
    if( length(control_column) != 1 ){
      print( paste( "More than one control sample for patient:", metadata$Patient[i] ) )
      print( "Metadata:" )
      print( metadata )
      stop()
    }else{
      case_counts = data$Counts[cl$bases,,,case_column]
      control_counts = data$Counts[cl$bases,,,control_column]
      case_coverage = data$Coverages[,,case_column]
      control_coverage = data$Coverages[,,control_column]
      
      cov_filter <- case_coverage[1,] >= cl$min_strand_cov &
        case_coverage[1,] <= cl$max_strand_cov
      
      count_filter <- case_counts[,1,] >= cl$min_strand_alt_support &
        case_counts[,2,] >= cl$min_strand_alt_support &
        control_counts[,1,] <= cl$max_strand_alt_support_control &
        control_counts[,2,] <= cl$max_strand_alt_support_control
      
      combined_filter <- matrix(
        rep( cov_filter, dim(count_filter)[1] ),
        nrow = dim(count_filter)[1], byrow=TRUE ) & count_filter
      ret[[metadata$Sample[i]]] <- which(colSums( combined_filter ) > 0)
      ## cat( paste( "Variant Sites in Sample(", metadata$Sample[i], "):", length( which(colSums( combined_filter ) > 0) ), "\n" ) )
      ## cat( paste( "Counts at Position", which(colSums( combined_filter ) > 0)[1], "\n" ) )
      ## cat( "Control:\n" )
      ## cat( str( control_counts[,,which(colSums( combined_filter ) > 0)[1]]) )
      ## cat( "Case:\n" )
      ## cat( str( case_counts[,,which(colSums( combined_filter ) > 0)[1]]) )
    }
  }
  return(ret)
}
