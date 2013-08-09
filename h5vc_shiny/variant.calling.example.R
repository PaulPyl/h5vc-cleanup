suppressPackageStartupMessages(library(h5vc))

callRegions <- list(
  "16" = c(29000000, 30000000),
  "22" = c(38000000, 40000000)
  )

calls = lapply(
  names(callRegions),
  function(chrom) {
    h5dapply("example.tally.hfs5", paste( "/ExampleStudy", chrom, sep = "/" ), 100000, callVariants, getSampleData("example.tally.hfs5", paste( "/ExampleStudy", chrom, sep = "/" )), range = callRegions[[chrom]], verbose = TRUE)
  })

names(calls) <- names(callRegions)

mergedCalls <- lapply(
  calls,
  function(l) {
    Reduce(
      function(a,b) {
        x = lapply( names(a), function(n) c(a[[n]], b[[n]]) );
        names(x) = names(a);
        x
      }, l )
  })

save( mergedCalls, callRegions, file = "example.tally.calls.RDa" )
