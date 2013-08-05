library(shiny)
shinyUI(pageWithSidebar(
  headerPanel("Tally Visualizer v0.001"),
  sidebarPanel(
    sliderInput("windowsize", 
                "Windowsize:", 
                min = 10,
                max = 300, 
                value = 50),

    selectInput("study", "Study:", 
                choices = studies),
    uiOutput("chromSelect"),
    numericInput("position", "Position to plot:", 30000000),
    uiOutput("patientSelect"),
    submitButton("Update Plot")
  ),
  # Show a plot of the generated distribution
  mainPanel(
    plotOutput("mmPlot", height="800px"),
    plotOutput("gmPlot", height="200px")
  )
))
