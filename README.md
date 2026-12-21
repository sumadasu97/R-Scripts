# R-Scripts
R scripts for data visualization and analysis.

## Pipeline launcher

Run `shiny::runApp()` from this repository to open the Shiny pipeline launcher.
Choose the Ocular or Methylation pipeline, select a folder containing its input
files, and click **Run pipeline**. The generated files are downloaded together
as a ZIP archive. Folder selection uploads the folder's files to the Shiny
server, so use this app only with data that is appropriate to upload to that
server.

The launcher uses `shiny`, `readxl`, `dplyr`, `tidyr`, `stringr`, `writexl`,
and `pheatmap`. The Methylation pipeline additionally uses `ggplot2`,
`clusterProfiler`, `org.Hs.eg.db`, and `enrichplot`. The Ocular pipeline accepts
CSV and Excel files with `Log₂ fold change`, `FDR p-value`, and `Name` columns.
The Methylation pipeline accepts Excel files with the columns used by the
Methylation Data Analysis Pipeline.
