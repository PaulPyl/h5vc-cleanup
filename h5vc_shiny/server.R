library(shiny)
shinyServer(function(input, output) {
  output$mmPlot <- renderPlot({
    if( is.null(input$patients) ){
      stop("No patients selected!")
    }
    data <- h5dapply(
      tallyFile,
      paste( input$base, input$chrom, sep = "/" ),
      names = c("Counts","Coverages"),
      blocksize = 3*input$windowsize,
      range = c( input$position - input$windowsize, input$position + input$windowsize ) )
    sampledata = getSampleData(
      tallyFile,
      paste( input$base, input$chrom, sep = "/" )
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
  output$patientSelect <- renderUI({
    sampledata = getSampleData(
      tallyFile,
      paste( input$base, input$chrom, sep = "/" )
      )
    patients <- unique( sampledata$Patient )
    checkboxGroupInput("patients", "Choose Patients", patients)
  })
})
