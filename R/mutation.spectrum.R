bases = c("A", "C", "G", "T")

mutationSpectrum <- function( variantCalls, genome, context = 1 ){
  transitions = c( "T>G" = "A>C", "T>C" = "A>G", "T>A" = "A>T", "G>C" = "C>G", "A>G" = "C>T", "C>A" = "G>T" )
  stopifnot(class(variantCalls) %in% c("data.frame","GRanges","DataFrame"))
  if( class( variantCalls ) == "GRanges" ){
    tmp = as.data.frame(elementMetadata(variantCalls)[,c("altAllele","refAllele","caseSample")])
    rownames(variantCalls) = NULL
    tmp$seqnames = variantCalls@seqnames
    tmp$start = variantCalls@ranges@start
  }else{
    tmp = variantCalls
  }
  tmp$Prefix = ""
  tmp$Suffix = ""
  tmp2 = tmp
  for( chrom in as.character(unique(tmp$seqnames)) ){
    queryid = which( tmp$seqnames == chrom )
    prefix = Views( genome[[chrom]]@unmasked, start = (tmp$start[queryid] - context), width = context )
    suffix = Views( genome[[chrom]]@unmasked, start = (tmp$start[queryid] + 1), width = context )
    tmp$Prefix[ queryid ] = as.character(prefix)
    tmp$Suffix[ queryid ] = as.character(suffix)
    tmp2$Prefix[ queryid ] = as.character(reverseComplement(prefix))
    tmp2$Suffix[ queryid ] = as.character(reverseComplement(suffix))
  }
  tmp2$refAllele = as.character(reverseComplement(DNAStringSet(tmp2$refAllele)))
  tmp2$altAllele = as.character(reverseComplement(DNAStringSet(tmp2$altAllele)))
  tmp = melt(
    table(
      rbind(
        tmp[,c("refAllele", "altAllele", "caseSample", "Prefix", "Suffix")],
        tmp2[,c("refAllele", "altAllele", "caseSample", "Prefix", "Suffix")]
        )
      )
    )
  tmp$Transition = paste(tmp$refAllele, tmp$altAllele, sep=">")
  subset(tmp, Transition %in% transitions)
}
