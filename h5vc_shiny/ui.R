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
      conditionalPanel(
        condition = "input.study != null",
        uiOutput("chromSelect"),
        conditionalPanel(
          condition = "input.chrom != null",
          uiOutput("positionSelect"),
          uiOutput("patientSelect"),
          uiOutput("variantSelect"),
          actionButton("nextVar",">>")
          )
        ),
      submitButton("Update Plot"),
      verbatimTextOutput("variantInfo")
      ),
    mainPanel(
      tabsetPanel(
        tabPanel( "Mismatch Plot", plotOutput("mmPlot", height="800px") ),
        tabPanel( "Variant Calls", tableOutput("varTable") ),
        tabPanel( "Variant Locations", tableOutput("locTable") )
      ))
  )
)
