library(rhdf5)
library(h5vc)

tallyFile = "example.tally.repack.hfs5"

file_content = h5ls(tallyFile)
file_content

getSampleData(tallyFile, "/ExampleStudy/22")
getSampleData(tallyFile, "/ExampleStudy/16")

library(rhdf5)
library(h5vc)

sampledata = getSampleData(
  tallyFile,
  "/ExampleStudy/16"
  )

variantSites <- h5mdapply(
  filename = tallyFile,
  group = "/ExampleStudy/16",
  blocksize = 50000,
  range = c(29900000,30000000),
  names = c("Coverages", "Counts"),
  dims = c(2,3),
  FUN = callVariants,
  sampledata
  )

sampleNames <- unique(unlist(lapply( variantSites, names )))
offsets = sapply( strsplit( names(variantSites), split=":"), function(x) as.integer(x[1]))
variantPositions = sapply(
  sampleNames,
  function(n) {
    unlist( lapply( 1:length(variantSites), function(i) variantSites[[i]][[n]] + offsets[i] ) )
  } )

variantPositions

#picking a position from Patient 8 primary sample
position = variantPositions$PT8PrimaryDNA[1]

windowsize = 100

data = h5mdapply( filename = tallyFile, group = "/ExampleStudy/16", blocksize = 50000, names = c("Coverages", "Counts"), dims = c(2,3), range = c(position - windowsize, position + windowsize) )

png("test.pt8.png", 1200, 1200)
mismatchPlot( data[[1]], sampledata, sampledata$Sample[ sampledata$Patient == "Patient8" ], windowsize, position )
dev.off()

png("test.pt8.small.png", 800, 600)
mismatchPlot( data[[1]], sampledata, sampledata$Sample[ sampledata$Patient == "Patient8" ], windowsize, position )
dev.off()


#picking a position from Patient 5 primary sample
position = variantPositions$PT5PrimaryDNA[1]

windowsize = 100

data = h5mdapply( filename = tallyFile, group = "/ExampleStudy/16", blocksize = 50000, names = c("Coverages", "Counts"), dims = c(2,3), range = c(position - windowsize, position + windowsize) )

png("test.pt5.png", 1200, 1200)
mismatchPlot( data[[1]], sampledata, sampledata$Sample[ sampledata$Patient == "Patient5" ], windowsize, position )
dev.off()

position = variantPositions$PT5PrimaryDNA[1]
windowsize = 30

data = h5mdapply( tallyFile, "/ExampleStudy/16", 50000, range = c(position - windowsize, position + windowsize) )

png("test.pt5.small.png", 800, 600)
mismatchPlot(
  data = data[[1]],
  sampledata,
  samples = sampledata$Sample[ sampledata$Patient == "Patient5" ],
  windowsize,
  position
  )
dev.off()

library(ggplot2)
library(reshape)
plotTheme = theme( axis.text.x  = element_text(angle=45, vjust=0.5, size=10))

#mutation spectra
mutationSpectra <- h5mdapply(
  filename = tallyFile,
  group = "/ExampleStudy/16",
  blocksize = 100000,
  range = c(29000000,30000000),
  names = c("Reference", "Counts"),
  dims = c(1,3),
  FUN = mutationSpectrum,
  sampledata
  )

plotData = melt( mutationSpectra )
colnames( plotData ) <- c( "Sample", "Mutation", "Count", "Bin" )
plotData$Bin = formatGenomicPosition( plotData$Bin )
png( "mutation.spectra.test.png", 800, 600 )
ggplot(
  data = plotData,
  aes( x = Mutation, y = Count, fill = Mutation )
  ) +
  geom_bar( stat = "identity" ) + facet_grid( Bin ~ Sample ) + plotTheme
dev.off()

plotData = melt( lapply( mutationSpectra, function(ms) ms / rowSums(ms)) )
colnames( plotData ) <- c( "Sample", "Mutation", "Count", "Bin" )
plotData$Bin = formatGenomicPosition( plotData$Bin )

png( "mutation.spectra.test.normalized.png", 800, 600 )
ggplot(
  data = plotData,
  aes( x = Mutation, y = Count, fill = Mutation )
  ) +
  geom_bar( stat = "identity" ) + facet_grid( Bin ~ Sample ) + plotTheme
dev.off()
