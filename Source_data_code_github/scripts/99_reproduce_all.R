source("./scripts/00_plot_helpers.R")

plot_scripts = list.files(
  "./scripts",
  pattern = "^[0-9]{2}_.+\\.R$",
  full.names = TRUE
)
plot_scripts = setdiff(
  plot_scripts,
  c(
    "./scripts/00_plot_helpers.R",
    "./scripts/99_reproduce_all.R"
  )
)

invisible(lapply(plot_scripts, source))
