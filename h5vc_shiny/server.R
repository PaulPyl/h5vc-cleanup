library(h5vc)
tallyFile = "example.tally.hfs5"
studies = subset( h5ls(tallyFile), otype == "H5I_GROUP" & group == "/" )$name
chroms = lapply( studies, function(study) subset( h5ls(tallyFile), otype == "H5I_GROUP" & group == paste( "/", study, sep = "" ) )$name )
names(chroms) = studies

library("TxDb.Hsapiens.UCSC.hg19.knownGene")
txdb = TxDb.Hsapiens.UCSC.hg19.knownGene


library(shiny)
shinyServer(function(input, output) {
  
  output$mmPlot <- renderPlot({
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
    print(input$study)
    print("---------------")
    selectInput("chrom", "Chromosome:", choices = chroms[[input$study]])
  })

  output$patientSelect <- renderUI({
    sampledata = getSampleData(
      tallyFile,
      paste( "/", input$study, "/", input$chrom, sep = "" )
      )
    patients <- unique( sampledata$Patient )
    checkboxGroupInput("patients", "Choose Patients", patients)
  })
})
