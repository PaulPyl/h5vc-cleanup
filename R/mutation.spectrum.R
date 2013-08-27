bases = c("A", "C", "G", "T")

mutationSpectrum <- function( variantCalls, genome, context = 1 ){
  tmp = as.data.frame(elementMetadata(variantCalls)[,c("altAllele","refAllele","caseSample")])
  rownames(variantCalls) = NULL
  tmp$Prefix = ""
  tmp$Suffix = ""
  for( chrom in as.character(unique(variantCalls@seqnames)) ){
    queryid = which( variantCalls@seqnames == chrom )
    tmp$Prefix[ queryid ] = as.character( Views( genome[[chrom]]@unmasked, start = (variantCalls@ranges@start[queryid] - context), width = context ) )
    tmp$Suffix[ queryid ] = as.character( Views( genome[[chrom]]@unmasked, start = (variantCalls@ranges@start[queryid] + 1), width = context ) )
  }
  melt(table(foo))
}
