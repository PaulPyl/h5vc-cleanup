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
  
  output$chromSelect <- renderUI({
    if( is.null(input$study) ){
      stop("A study must be selected before choosing a chromosome.")
    }
    selectInput("chrom", "Chromosome:", choices = chroms[[input$study]])
  })

  output$positionSelect <- renderUI({
    if( !( is.null(input$study) | is.null(input$chrom) ) ){
      numericInput("position", "Position:", value = input$variant, min = input$windowsize + 1, max = chromlengths[[input$study]][[input$chrom]] - input$windowsize - 1)
    }
  })

  output$patientSelect <- renderUI({
    if( !( is.null(input$study) | is.null(input$chrom) ) ){
      sampledata = getSampleData(
        tallyFile,
        paste( "/", input$study, "/", input$chrom, sep = "" )
        )
      patients <- unique( sampledata$Patient )
      checkboxGroupInput("patients", "Choose Patients", patients)
    }else{
      stop( "Study and Chromosome are not selected!" )
    }
  })

  output$variantSelect <- renderUI({
    if( !( is.null(input$study) | is.null(input$chrom) | is.null(input$patients) ) ){
      sampledata = getSampleData(
        tallyFile,
        paste( "/", input$study, "/", input$chrom, sep = "" )
        )
      selectInput("variant", "Choose Variant", subset( varTab, Sample %in% subset( sampledata, Patient %in% input$patients )$Sample & Chromosome == input$chrom)$Position )
    }
  })
  
  output$varTable <- renderTable( { varTab } )
  output$locTable <- renderTable( { varAnnotation } )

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
