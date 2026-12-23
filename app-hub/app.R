library(shiny)

applications <- list(
  ocular = list(
    name = "Ocular Data Analysis Pipeline",
    description = paste(
      "The linked project is currently an R script rather than a Shiny app.",
      "Wrap its inputs and outputs in a Shiny interface and deploy it before adding a launch URL."
    ),
    url = Sys.getenv("APP_OCULAR_URL"),
    source = "https://github.com/sumadasu97/Occular-Data-Analysis-Pipeline"
  ),
  methylation = list(
    name = "Methylation Data Analysis Pipeline",
    description = "Launch the independently deployed methylation analysis application.",
    url = Sys.getenv("APP_METHYLATION_URL"),
    source = "https://github.com/sumadasu97/Methylation-Data-Analysis-Pipeline"
  )
)

app_names <- vapply(applications, `[[`, character(1), "name")

ui <- fluidPage(
  titlePanel("Data Analysis Applications"),
  p("Choose an application to view its details and open it."),
  selectInput(
    "application",
    "Application",
    choices = app_names,
    selected = names(applications)[[1]]
  ),
  uiOutput("application_details")
)

server <- function(input, output, session) {
  output$application_details <- renderUI({
    app <- applications[[input$application]]
    app_url <- trimws(app$url)

    launch_control <- if (grepl("^https?://", app_url, ignore.case = TRUE)) {
      tags$a(
        "Launch application",
        href = app_url,
        target = "_blank",
        rel = "noopener noreferrer",
        class = "btn btn-primary"
      )
    } else {
      div(
        class = "alert alert-warning",
        "No launch URL is configured. Deploy this app, then set its URL in the corresponding environment variable."
      )
    }

    tagList(
      h3(app$name),
      p(app$description),
      launch_control,
      p(class = "mt-3", "Project source: ", tags$a(app$source, href = app$source))
    )
  })
}

shinyApp(ui, server)
