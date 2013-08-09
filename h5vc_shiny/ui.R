library(shiny)
shinyUI(
  pageWithSidebar(

    headerPanel("Tally Visualizer v0.001"),

    sidebarPanel(
      sliderInput("windowsize", 
                  "Windowsize:", 
                  min = 10,
                  max = 300, 
                  value = 50),

      selectInput("study", "Study:", choices = studies),
      uiOutput("chromSelect"),
      uiOutput("positionSelect"),
      uiOutput("patientSelect"),
      uiOutput("variantSelect"),
      submitButton("Update Plot"),
      
      verbatimTextOutput("variantInfo")
      ),
    mainPanel(
      tabsetPanel(
        tabPanel( "Mismatch Plot", plotOutput("mmPlot", height="800px") ),
        tabPanel( "Variant Calls", tableOutput("varTable") )
      ))
  )
)
