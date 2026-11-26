suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(openxlsx)
  library(patchwork)
})

source_data_root = "./data"
reproduced_figure_root = "./reproduced_figures"
dir.create(reproduced_figure_root, recursive = TRUE, showWarnings = FALSE)

palette_omics = c(
  Metabolomics = "#F05A7E",
  Lipidomics = "#4F73E8",
  Proteomics = "#16B5D9"
)

palette_severity = c(
  Control = "#AB89B2",
  Mild = "#C5CEFE",
  Severe = "#E23D24"
)

theme_source = function(legend = "right", base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line = element_line(linewidth = 0.4, colour = "black"),
      axis.ticks = element_line(linewidth = 0.4, colour = "black"),
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "grey90", colour = "black", linewidth = 0.4),
      strip.text = element_text(face = "bold"),
      legend.position = legend
    )
}

save_source_pdf = function(plot, file_name, width, height) {
  ggsave(
    file.path(reproduced_figure_root, file_name),
    plot,
    width = width,
    height = height,
    device = grDevices::cairo_pdf,
    limitsize = FALSE
  )
}

read_source_sheet = function(file_name, sheet) {
  openxlsx::read.xlsx(file.path(source_data_root, file_name), sheet = sheet)
}
