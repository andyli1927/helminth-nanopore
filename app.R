# Optional local Shiny front end for existing HNAP output tables.
source("dashboard.R",local=TRUE)
library(shiny)
ui <- fluidPage(
  tags$head(tags$style(HTML("body{background:#edf3f5;color:#153643} .wrap{margin:18px auto;max-width:1320px}
    .inputs{display:flex;flex-wrap:wrap;gap:18px;align-items:center}
    iframe{width:100%;height:1120px;border:0} .shiny-input-container{max-width:280px}"))),
  div(class="wrap",h3("HNAP  /  Local QC dashboard"),
      p("Select aggregate tables from the same run. Keep this app on your own machine."),
      div(class="inputs",fileInput("sum","Summary CSV",accept=".csv"),
          fileInput("profiles","Profiles CSV",accept=".csv"),
          fileInput("expected","Reported figures CSV (optional)",accept=".csv"),
          downloadButton("save","Save dashboard")),
      uiOutput("dashboard")))
server <- function(input,output,session) {
  page <- reactive({
    req(input$sum,input$profiles)
    reference <- if (is.null(input$expected)) NULL else input$expected$datapath
    tryCatch(dashboard_html(input$sum$datapath,input$profiles$datapath,reference),
             error=function(e) validate(need(FALSE,conditionMessage(e))))
  })
  output$dashboard <- renderUI({
    tags$iframe(title="QC report",sandbox="allow-scripts allow-downloads",srcdoc=page())
  })
  output$save <- downloadHandler(filename="HNAP-dashboard.html",content=function(file)
    writeLines(enc2utf8(page()),file,useBytes=TRUE))
}
shinyApp(ui,server)
