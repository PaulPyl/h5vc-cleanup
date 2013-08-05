base = subset( h5ls(tallyFile), otype == "H5I_GROUP" & group == "/" )$name
chroms = subset( h5ls(tallyFile), otype == "H5I_GROUP" & group == base )$name

library(shiny)
shinyUI(pageWithSidebar(
  headerPanel("Tally Visualizer v0.001"),
  sidebarPanel(
    sliderInput("windowsize", 
                "Windowsize:", 
                min = 10,
                max = 300, 
                value = 50),
    selectInput("chrom", "Chromosome:", 
                choices = chroms),

    numericInput("position", "Position to plot:", 30000000),
    uiOutput("patientSelect")
  ),
  # Show a plot of the generated distribution
  mainPanel(
    plotOutput("mmPlot")
  )
))
