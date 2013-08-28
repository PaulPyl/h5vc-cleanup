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
  tmp$Transition = paste(tmp$refAllele, tmp$altAllele, sep=">")
  for( chrom in as.character(unique(tmp$seqnames)) ){
    queryid = which( tmp$seqnames == chrom )
    tmp$Prefix[ queryid ] = as.character(Views( genome[[chrom]]@unmasked, start = (tmp$start[queryid] - context), width = context ))
    tmp$Suffix[ queryid ] = as.character(Views( genome[[chrom]]@unmasked, start = (tmp$start[queryid] + 1), width = context ))
  }
  toReverse = tmp$Transition %in% names(transitions)
  tmp$Prefix[toReverse] = as.character( reverseComplement( DNAStringSet( tmp$Prefix[toReverse] ) ) )
  tmp$Suffix[toReverse] = as.character( reverseComplement( DNAStringSet( tmp$Suffix[toReverse] ) ) )
  tmp$Transition[ toReverse ] = transitions[ tmp$Transition[toReverse] ]
  tmp = melt(
    table(
      rbind(
        tmp[,c("refAllele", "altAllele", "caseSample", "Prefix", "Suffix")],
        tmp2[,c("refAllele", "altAllele", "caseSample", "Prefix", "Suffix")]
        )
      )
    )
  tmp
}
