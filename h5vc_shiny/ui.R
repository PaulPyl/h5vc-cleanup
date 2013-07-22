groups = subset( h5ls(tallyFile), otype == "H5I_DATASET" & name == "Counts" )$group

library(shiny)
shinyUI(pageWithSidebar(
  headerPanel("Tally Visualizer v0.001"),
  sidebarPanel(
    sliderInput("windowsize", 
                "Windowsize:", 
                min = 10,
                max = 1000, 
                value = 50),
    selectInput("group", "Choose a Group:", 
                choices = groups),

    numericInput("position", "Position to plot:", 30000000),
    uiOutput("patientSelect")
  ),
  # Show a plot of the generated distribution
  mainPanel(
    plotOutput("mmPlot")
  )
))
