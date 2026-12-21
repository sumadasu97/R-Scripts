library(shiny)

options(shiny.maxRequestSize = 1024^3)

pipeline_choices <- c(
  "Ocular Data Analysis Pipeline" = "ocular",
  "Methylation Data Analysis Pipeline" = "methylation"
)

ui <- fluidPage(
  tags$head(
    tags$title("Data Analysis Pipeline Launcher"),
    tags$style(HTML("
      body { background: #f4f7fb; color: #17233c; }
      .container-fluid { max-width: 1180px; padding-top: 30px; }
      .app-header { margin-bottom: 28px; }
      .app-header h1 { font-weight: 700; }
      .panel-card {
        background: #fff; border: 1px solid #e1e7f0; border-radius: 12px;
        padding: 24px; box-shadow: 0 8px 24px rgba(27, 45, 80, .06);
      }
      .btn-primary { background: #2857c5; border-color: #2857c5; }
      .status { margin-top: 18px; white-space: pre-wrap; }
    ")),
    tags$script(HTML("
      document.addEventListener('DOMContentLoaded', function() {
        var folderInput = document.getElementById('data_folder');
        if (folderInput) {
          folderInput.setAttribute('webkitdirectory', '');
          folderInput.setAttribute('directory', '');
        }
      });
    "))
  ),
  div(
    class = "app-header",
    h1("Data Analysis Pipeline Launcher"),
    p("Choose an analysis pipeline, select a data folder, and run the analysis.")
  ),
  div(
    class = "panel-card",
    selectInput(
      "pipeline", "Pipeline",
      choices = pipeline_choices,
      selected = unname(pipeline_choices[[1]])
    ),
    fileInput(
      "data_folder", "Data folder",
      multiple = TRUE,
      accept = c(".csv", ".xls", ".xlsx")
    ),
    helpText("Choose a folder in the file picker. Supported input files: CSV and Excel."),
    actionButton("run", "Run pipeline", class = "btn-primary"),
    div(class = "status", textOutput("status")),
    uiOutput("results")
  )
)

read_input_file <- function(file) {
  extension <- tolower(tools::file_ext(file$name))
  if (extension == "csv") {
    utils::read.csv(file$datapath, check.names = FALSE)
  } else {
    readxl::read_excel(file$datapath)
  }
}

run_ocular_pipeline <- function(files, output_dir) {
  required_columns <- c("Log₂ fold change", "FDR p-value", "Name")
  frames <- lapply(seq_len(nrow(files)), function(i) {
    data <- read_input_file(files[i, ])
    missing <- setdiff(required_columns, names(data))
    if (length(missing)) {
      stop(
        sprintf("'%s' is missing required columns: %s",
                files$name[[i]], paste(missing, collapse = ", ")),
        call. = FALSE
      )
    }

    names(data)[match(required_columns, names(data))] <-
      c("log2FC", "pvalue", "Genes")
    data <- data[
      (data$log2FC >= 1 | data$log2FC <= -1) & data$pvalue <= 0.05,
      ,
      drop = FALSE
    ]
    data$source_file <- files$name[[i]]
    data
  })

  merged <- dplyr::bind_rows(frames)
  if (!nrow(merged)) {
    stop("No rows passed the log2 fold-change and p-value filters.", call. = FALSE)
  }
  writexl::write_xlsx(merged, file.path(output_dir, "merged_filtered_results.xlsx"))

  counts <- dplyr::count(merged, Genes, sort = TRUE, name = "Occurrences")
  writexl::write_xlsx(counts, file.path(output_dir, "element_counts.xlsx"))
  shared_genes <- counts[counts$Occurrences == max(counts$Occurrences, na.rm = TRUE), ]
  writexl::write_xlsx(shared_genes, file.path(output_dir, "shared_genes.xlsx"))

  shared_expression <- merged[merged$Genes %in% shared_genes$Genes, , drop = FALSE]
  utils::write.csv(
    shared_expression,
    file.path(output_dir, "SharedGenes_WithExpressions.csv"),
    row.names = FALSE
  )
  plots <- shared_expression[
    ,
    intersect(c("Genes", "log2FC", "pvalue", "source_file"), names(shared_expression)),
    drop = FALSE
  ]
  plots$Day <- as.numeric(stringr::str_extract(plots$source_file, "(?<=D)\\d+"))
  utils::write.csv(plots, file.path(output_dir, "Plots_file.csv"), row.names = FALSE)

  reshaped <- dplyr::summarise(
    dplyr::group_by(plots, Genes, Day),
    log2FC = mean(log2FC, na.rm = TRUE),
    .groups = "drop"
  )
  reshaped <- tidyr::pivot_wider(
    reshaped,
    names_from = Day,
    values_from = log2FC,
    names_prefix = "D"
  )
  utils::write.csv(
    reshaped,
    file.path(output_dir, "reshaped_genes.csv"),
    row.names = FALSE
  )

  matrix_data <- as.data.frame(reshaped)
  rownames(matrix_data) <- matrix_data$Genes
  matrix_data$Genes <- NULL
  matrix_data <- as.matrix(matrix_data)
  storage.mode(matrix_data) <- "numeric"
  matrix_data <- matrix_data[stats::complete.cases(matrix_data), , drop = FALSE]
  if (nrow(matrix_data) > 1 && ncol(matrix_data) > 1) {
    grDevices::png(file.path(output_dir, "shared_genes_heatmap.png"),
                   width = 1200, height = 900, res = 120)
    on.exit(grDevices::dev.off(), add = TRUE)
    pheatmap::pheatmap(
      matrix_data,
      color = grDevices::colorRampPalette(c("navy", "white", "firebrick3"))(50),
      scale = "row",
      cluster_cols = FALSE,
      main = "Shared genes"
    )
  }

  invisible(c(
    "merged_filtered_results.xlsx",
    "element_counts.xlsx",
    "shared_genes.xlsx",
    "SharedGenes_WithExpressions.csv",
    "Plots_file.csv",
    "reshaped_genes.csv",
    if (nrow(matrix_data) > 1 && ncol(matrix_data) > 1) "shared_genes_heatmap.png"
  ))
}

run_methylation_pipeline <- function(files, output_dir) {
  required_columns <- c(
    "Control methylation level",
    "Case methylation level",
    "Macaca fascicularis (Macaca_fascicularis_6.0.111) _Gene",
    "p-value", "Chromosome", "Region", "Day"
  )
  input_files <- files[tolower(tools::file_ext(files$name)) %in% c("xls", "xlsx"), ]
  if (!nrow(input_files)) {
    stop("The methylation pipeline requires at least one Excel (.xls or .xlsx) file.",
         call. = FALSE)
  }

  frames <- lapply(seq_len(nrow(input_files)), function(i) {
    data <- read_input_file(input_files[i, ])
    missing <- setdiff(required_columns, names(data))
    if (length(missing)) {
      stop(
        sprintf("'%s' is missing required columns: %s",
                input_files$name[[i]], paste(missing, collapse = ", ")),
        call. = FALSE
      )
    }

    region_parts <- strsplit(as.character(data$Region), "..", fixed = TRUE)
    if (any(lengths(region_parts) != 2L)) {
      stop(sprintf("'%s' contains Region values that are not formatted as start..end.",
                   input_files$name[[i]]), call. = FALSE)
    }
    data$Start <- vapply(region_parts, `[[`, character(1), 1L)
    data$End <- vapply(region_parts, `[[`, character(1), 2L)
    data$Methylation_Difference <-
      data[["Case methylation level"]] - data[["Control methylation level"]]
    data <- data[
      !is.na(data$Chromosome) & data$Chromosome != "X" &
        (data$Methylation_Difference >= 0.25 |
           data$Methylation_Difference <= -0.25),
      ,
      drop = FALSE
    ]
    data.frame(
      Chromosome = data$Chromosome,
      Start = data$Start,
      End = data$End,
      Case_methylation_level = data[["Case methylation level"]],
      Control_methylation_level = data[["Control methylation level"]],
      Macaca_fascicularis_Gene =
        data[["Macaca fascicularis (Macaca_fascicularis_6.0.111) _Gene"]],
      Methylation_Difference = data$Methylation_Difference,
      P_Value = data[["p-value"]],
      Day = data$Day,
      check.names = FALSE
    )
  })

  merged <- dplyr::bind_rows(frames)
  if (!nrow(merged)) {
    stop("No rows passed the methylation-difference filter.", call. = FALSE)
  }
  writexl::write_xlsx(merged, file.path(output_dir, "processed_merged_data.xlsx"))
  utils::write.csv(
    merged,
    file.path(output_dir, "processed_merged_data.csv"),
    row.names = FALSE
  )

  plot_data <- tidyr::pivot_longer(
    merged,
    cols = c(Case_methylation_level, Control_methylation_level),
    names_to = "Variable",
    values_to = "Value"
  )
  density_plot <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = Value, colour = Variable, fill = Variable)
  ) +
    ggplot2::geom_density(alpha = 0.4) +
    ggplot2::facet_wrap(~Day, scales = "free_y") +
    ggplot2::labs(
      title = "Methylation density by timepoint",
      x = "Methylation level",
      y = "Density"
    ) +
    ggplot2::theme_minimal()
  ggplot2::ggsave(
    file.path(output_dir, "methylation_density_plots.png"),
    plot = density_plot,
    width = 10,
    height = 7
  )

  gene_ids <- unique(stats::na.omit(merged$Macaca_fascicularis_Gene))
  if (!length(gene_ids)) {
    stop("No gene IDs are available for KEGG enrichment.", call. = FALSE)
  }
  entrez_ids <- clusterProfiler::bitr(
    gene_ids,
    fromType = "ALIAS",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db::org.Hs.eg.db
  )
  if (!nrow(entrez_ids)) {
    stop("No gene IDs could be mapped for KEGG enrichment.", call. = FALSE)
  }
  enrichment <- clusterProfiler::enrichKEGG(
    gene = unique(entrez_ids$ENTREZID),
    organism = "hsa",
    pvalueCutoff = 0.05
  )
  enrichment_data <- as.data.frame(enrichment)
  utils::write.csv(
    enrichment_data,
    file.path(output_dir, "kegg_enrichment.csv"),
    row.names = FALSE
  )
  generated <- c(
    "processed_merged_data.xlsx",
    "processed_merged_data.csv",
    "methylation_density_plots.png",
    "kegg_enrichment.csv"
  )
  if (nrow(enrichment_data)) {
    grDevices::png(file.path(output_dir, "kegg_pathways.png"),
                   width = 1200, height = 900, res = 120)
    on.exit(grDevices::dev.off(), add = TRUE)
    print(enrichplot::dotplot(enrichment, showCategory = 15) +
            ggplot2::ggtitle("Top enriched pathways"))
    generated <- c(generated, "kegg_pathways.png")
  }
  invisible(generated)
}

server <- function(input, output, session) {
  status <- reactiveVal("Select a folder to upload its data files.")
  completed_run <- reactiveVal(NULL)

  observeEvent(list(input$pipeline, input$data_folder), {
    completed_run(NULL)
    status("Selection updated. Click Run pipeline when ready.")
  }, ignoreInit = TRUE)

  observeEvent(input$run, {
    if (is.null(input$data_folder)) {
      status("Select a folder before running the pipeline.")
      return()
    }
    files <- input$data_folder
    files <- files[tolower(tools::file_ext(files$name)) %in%
                     c("csv", "xls", "xlsx"), , drop = FALSE]
    if (!nrow(files)) {
      status("No supported CSV or Excel files were found in the selected folder.")
      completed_run(NULL)
      return()
    }

    status("Running pipeline...")
    completed_run(NULL)
    output_dir <- tempfile("pipeline-results-")
    if (!dir.create(output_dir)) {
      status("Could not create a temporary output folder.")
      return()
    }

    tryCatch({
      withProgress(message = "Running analysis", value = 0, {
        incProgress(0.1, detail = "Processing input files")
        generated <- if (identical(input$pipeline, "ocular")) {
          run_ocular_pipeline(files, output_dir)
        } else {
          run_methylation_pipeline(files, output_dir)
        }
        incProgress(0.9, detail = "Preparing results")
      })
      completed_run(list(path = output_dir, files = generated, pipeline = input$pipeline))
      status(sprintf("Pipeline completed successfully. Generated: %s",
                     paste(generated, collapse = ", ")))
    }, error = function(error) {
      unlink(output_dir, recursive = TRUE)
      status(paste("Pipeline failed:", conditionMessage(error)))
      showNotification(conditionMessage(error), type = "error", duration = NULL)
    })
  })

  output$status <- renderText(status())
  output$results <- renderUI({
    run <- completed_run()
    if (is.null(run)) {
      return(NULL)
    }
    tagList(
      br(),
      downloadButton("download_results", "Download results (.zip)"),
      tags$ul(lapply(run$files, tags$li))
    )
  })

  output$download_results <- downloadHandler(
    filename = function() paste0(completed_run()$pipeline, "-results.zip"),
    content = function(file) {
      run <- completed_run()
      req(run)
      old_directory <- getwd()
      on.exit(setwd(old_directory), add = TRUE)
      setwd(run$path)
      utils::zip(file, run$files)
    }
  )
}

shinyApp(ui, server)
