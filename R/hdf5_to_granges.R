bases = c( "A", "C", "G", "T", "N" )

hdf5_to_granges <-
function( filename, alt_count_cutoff = 1 ){
  data = h5dump( filename )
  grlist = list()
  for( group in names(data) ){
    for( chrom in names(data[[group]]) ){
      tmpdata = data[[group]][[chrom]]
      metadata = get.sample.metadata( filename, paste( "/", group, chrom, sep = "/" ) )
      counts_sufficient = tmpdata$Counts[5:8,,,] #extract only the middle bin of sequencing cycles (i.e. high confidence calls)
      counts = tmpdata$Counts[5:8,,,]
      counts_sufficient = counts_sufficient >= alt_count_cutoff #do we have enought support for an alternative allele
      counts_sufficient = counts_sufficient[,1,,] & counts_sufficient[,2,,] # merge forward and reverse strand
#      counts = counts[,1,,] + counts[,2,,] # merge forward and reverse strands
      gr = GRanges( chrom, ranges = IRanges( start = tmpdata$Position + 1, width = 1 ) ) #We used 0-based coordinates in the python code, therfore +1
      for( i in 1:nrow(metadata) ){
        sample_cov = paste( metadata$Sample[i], "Cov", sep = "_" )
        values(gr)[[ sample_cov ]] <- rowSums( t( tmpdata$Coverages[ ,,metadata$Column[i] ] ) )
        sample_alt = paste( metadata$Sample[i], "Alt", sep = "_" )
        values(gr)[[ sample_alt ]] <- apply( counts_sufficient[,,i], 2, function(y) {
          w = which(y);
          if(sum(y) == 0){
            b = c("None")
          }else{
            b = bases[w]
          }
          paste( b, collapse = ",") } )
        sample_alt_sup = paste( metadata$Sample[i], "AltSup", sep = "_" )
        values(gr)[[ sample_alt_sup ]] <- apply( counts[,,,i], 3, function(y) {
          #print( "Dimension:" )
          #print( dim( y ) )
          sel = y >= alt_count_cutoff
          sel = sel[,1] & sel[,2]
          y = y[,1] + y[,2]
          w = which(sel);
          if(length(w) == 0){
            sup = c("None")
          }else{
            sup = y[w]
          }
          paste( sup, collapse = ",") } )
      }      
      gr$Reference = bases[ tmpdata$Reference + 1 ]
      grlist[[ paste( group, chrom, sep = "/" ) ]] = gr
    }
  }
  return( GRangesList(grlist) )
}
