# R-Scripts
R scripts for data visualization and Analysis

## Launching the analysis applications

The application hub in `app-hub/` lets users choose an application and opens
it in a new tab. Each Shiny application must be deployed separately; the hub
does not combine their server processes.

Set the deployed application URLs before starting the hub:

```r
Sys.setenv(
  APP_METHYLATION_URL = "https://your-deployed-methylation-app-url",
  APP_OCULAR_URL = "https://your-deployed-ocular-app-url"
)
shiny::runApp("app-hub")
```

The methylation project includes a Shiny app that can be deployed separately.
The ocular project is currently an R script, so it needs a Shiny interface
before it can be launched from the hub. Until a URL is configured, the hub
shows a setup message instead of a non-working launch button.
