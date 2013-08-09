library(h5vc)
tallyFile = "example.tally.hfs5"
studies = subset( h5ls(tallyFile), otype == "H5I_GROUP" & group == "/" )$name
chroms = lapply( studies, function(study) subset( h5ls(tallyFile), otype == "H5I_GROUP" & group == paste( "/", study, sep = "" ) )$name )
names(chroms) = studies

chromlengths = lapply( names(chroms), function(study) { lapply(chroms[[study]], function(chrom) as.integer(subset( h5ls(tallyFile), otype == "H5I_DATASET" & group == paste( "/", study, "/", chrom, sep = "" ) & name == "Reference" )$dim) ) } )
names(chromlengths) = names(chroms)
for( study in names(chroms) ) {names(chromlengths[[study]]) = chroms[[study]]}

varTab = melt(lapply( mergedCalls, function(chrom) { chrom[ lapply(chrom, length) > 0 ] } ))
colnames(varTab) = c("Position", "Sample", "Chromosome")
varTab <- varTab[,c("Chromosome", "Position", "Sample")]

library("TxDb.Hsapiens.UCSC.hg19.knownGene")
txdb = TxDb.Hsapiens.UCSC.hg19.knownGene

varGR = GRanges( paste( "chr", varTab$Chromosome, sep="" ), ranges = IRanges( start = varTab$Position, width = 1 ), sample = varTab$Sample )

varLoc = locateVariants( varGR, txdb, AllVariants() )

varAnnotation = subset(as.data.frame(varLoc), LOCATION != "intergenic")[,c("seqnames","start","LOCATION","GENEID","QUERYID")]

varTab$ID = seq( nrow(varTab) )

library(shiny)
shinyServer(function(input, output) {
  
  output$mmPlot <- renderPlot({
    if( input$position <= input$windowsize ){
      stop("Position must be at least windowsize + 1")
    }
    if( is.null(input$patients) ){
      stop("No patients selected!")
    }
    data <- h5dapply(
      tallyFile,
      paste( "/", input$study, "/", input$chrom, sep = "" ),
      names = c("Counts","Coverages"),
      blocksize = 3*input$windowsize,
      range = c( input$position - input$windowsize, input$position + input$windowsize ) )
    sampledata = getSampleData(
      tallyFile,
      paste( "/", input$study, "/", input$chrom, sep = "" )
      )
    p <- mismatchPlot(
      data = data[[1]],
      sampledata,
      samples = sampledata$Sample[ sampledata$Patient %in% input$patients ],
      input$windowsize,
      input$position
      )
    print(p)
  }, height = 800)
  
  output$gmPlot <- renderPlot({
    if( input$position <= input$windowsize ){
      stop("Position must be at least windowsize + 1")
    }
    if( is.null(input$patients) ){
      stop("No patients selected!")
    }
    gr = GRanges( paste( "chr", input$chrom, sep="" ), ranges = IRanges( start = input$position - input$windowsize, end = input$position + input$windowsize ) )
    gr = exonsByOverlaps( txdb, gr, columns = c("GENEID") )
    print(gr)
    gm = ggplot( subset( as.data.frame( gr ), !is.na(GENEID) ) ) +
      ggplot2::geom_rect( aes( xmin = start, ymin = 0, xmax = end, ymax = 1 ) ) +
      xlim( input$position - input$windowsize, input$position + input$windowsize ) +
      theme(axis.text.x = element_text(angle=45, vjust=0.5, size = 12) )
    print(gm)
  }, height = 200)

  output$chromSelect <- renderUI({
    if( is.null(input$study) ){
      stop("No study selected!")
    }
    selectInput("chrom", "Chromosome:", choices = chroms[[input$study]])
  })

  output$positionSelect <- renderUI({
    if( is.null(input$study) ){
      stop("No study selected!")
    }
    if( is.null(input$chrom) ){
      stop("No chromosome selected!")
    }
    numericInput("position", "Position:", value = input$variant, min = input$windowsize + 1, max = chromlengths[[input$study]][[input$chrom]] - input$windowsize - 1)
  })

  output$patientSelect <- renderUI({
    if( is.null(input$study) ){
      stop("No study selected!")
    }
    if( is.null(input$chrom) ){
      stop("No chromosome selected!")
    }
    sampledata = getSampleData(
      tallyFile,
      paste( "/", input$study, "/", input$chrom, sep = "" )
      )
    patients <- unique( sampledata$Patient )
    checkboxGroupInput("patients", "Choose Patients", patients)
  })

  output$variantSelect <- renderUI({
    if( is.null(input$study) ){
      stop("No study selected!")
    }
    if( is.null(input$chrom) ){
      stop("No chromosome selected!")
    }
    if( is.null(input$patients) ){
      stop("No patients selected!")
    }
    sampledata = getSampleData(
      tallyFile,
      paste( "/", input$study, "/", input$chrom, sep = "" )
      )
    selectInput("variant", "Choose Variant", subset( varTab, Sample %in% subset( sampledata, Patient %in% input$patients )$Sample & Chromosome == input$chrom)$Position )
  })
  
  output$varTable <- renderTable( { varTab } )

  output$variantInfo <- renderPrint({
    chrom   = input$chrom
    pos     = input$variant
    samples = subset( varTab, Chromosome == chrom & Position == pos )
    ids     = samples$ID
    samples = samples$Sample
    sampledata = getSampleData(
      tallyFile,
      paste( "/", input$study, "/", input$chrom, sep = "" )
      )
    data = h5dapply(
      tallyFile,
      paste( "/", input$study, "/", input$chrom, sep = "" ),
      names = c("Counts","Coverages", "Reference"),
      blocksize = 3*input$windowsize,
      range = c( input$position - 1, input$position ),
      dims = c(4,3,1) )[[1]]
    l = list( "Chromosome" = chrom, "Position" = pos, "Samples" = samples, "Data" = data )
    counts = l$Data$Counts[5:8,subset(sampledata, Sample %in% samples)$Column,,,drop=FALSE]
    coverages = l$Data$Coverages[subset(sampledata, Sample %in% samples)$Column,,]
    global_alts = which( apply( counts, 1, sum ) > 0 )
    ret = lapply(
      samples,
      function(sample){
        counts = l$Data$Counts[5:8,subset(sampledata, Sample == sample)$Column,,]
        coverage = l$Data$Coverages[subset(sampledata, Sample == sample)$Column,,]
        list(
          AltCounts = paste( counts[global_alts,1] + counts[global_alts,2], sep = "," ),
          Depth = sum(coverage)
          )
      }
      )
    names(ret) = samples
    ret$Global = list("Ref" = bases[l$Data$Reference], "Alt" = paste( bases[ global_alts], sep = "," ) )
    ret$Annotations = subset( varAnnotation, QUERYID %in% ids )
    print(ret)
  })
})
