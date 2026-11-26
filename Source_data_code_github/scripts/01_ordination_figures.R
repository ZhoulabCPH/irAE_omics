source("./scripts/00_plot_helpers.R")

source_file <- "SourceData_ordination.xlsx"
pcoa <- read_source_sheet(source_file, "PCoA_scores")
permanova <- read_source_sheet(source_file, "PERMANOVA")
plsda <- read_source_sheet(source_file, "PLSDA_scores")
permutations <- read_source_sheet(source_file, "PLSDA_permutations")
models <- read_source_sheet(source_file, "PLSDA_models")

stopifnot(nrow(pcoa) == 4L * 47L, nrow(plsda) == 3L * 47L,
          nrow(permanova) == 4L * 3L,
          nrow(permutations) == 3L * 501L,
          all(c("pairs", "p.adjusted") %in% names(permanova)))

severity_colours <- c(Control = "#A887B2", Mild = "#C6CEFB", Severe = "#E45035")
binary_colours <- c("Non-severe irAE" = "#A887B2", "Severe irAE" = "#E45035")
theme_ordination <- function() {
  theme_minimal(base_size = 8.5) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#E8E8EB", linewidth = 0.3),
      axis.title = element_text(size = 8),
      axis.text = element_text(size = 7.5, colour = "#222222"),
      plot.title = element_text(size = 9.2, face = "bold", hjust = 0),
      plot.margin = margin(5, 6, 5, 6),
      legend.position = "none"
    )
}

ordination_plot <- function(data, label, method, colours, show_legend = FALSE) {
  x <- data[data$Omics == label, ]
  stopifnot(nrow(x) == 47L)
  x$Group <- factor(x$Group, levels = names(colours))
  name <- if (label == "Targeted lipidomics") "Widely targeted lipidomics" else label
  ggplot(x, aes(Axis1, Axis2, colour = Group, fill = Group)) +
    geom_hline(yintercept = 0, linewidth = 0.3, linetype = "dashed") +
    geom_vline(xintercept = 0, linewidth = 0.3, linetype = "dashed") +
    stat_ellipse(level = 0.95, linewidth = 0.45, show.legend = FALSE) +
    geom_point(size = 1.65, alpha = 0.92) +
    scale_colour_manual(values = colours, drop = FALSE) +
    scale_fill_manual(values = colours, drop = FALSE) +
    labs(title = name,
         x = sprintf("%s dimension 1 (%.1f%%)", method, x$Axis1_percent[1]),
         y = sprintf("%s dimension 2 (%.1f%%)", method, x$Axis2_percent[1])) +
    theme_ordination() +
    theme(legend.position = if (show_legend) "top" else "none",
          legend.title = element_blank(),
          legend.key.width = grid::unit(0.6, "cm"))
}

permanova_plot <- function(label) {
  x <- permanova[permanova$Omics == label, ]
  stopifnot(nrow(x) == 3L)
  pairs <- c("Severe vs Control", "Severe vs Mild", "Mild vs Control")
  p <- vapply(pairs, function(pair) {
    target <- strsplit(pair, " vs ", fixed = TRUE)[[1]]
    found <- x$p.adjusted[vapply(strsplit(x$pairs, " vs ", fixed = TRUE),
                                function(parts) setequal(parts, target), logical(1))]
    stopifnot(length(found) == 1L)
    found
  }, numeric(1))
  display <- data.frame(
    y = 3:1,
    text = sprintf("%s: FDR P = %.3f", pairs, p),
    colour = c(severity_colours["Severe"], severity_colours["Severe"], severity_colours["Mild"])
  )
  ggplot(display, aes(x = 0, y = y)) +
    geom_text(aes(label = text), hjust = 0, size = 2.9, colour = "#333333") +
    annotate("text", x = 0, y = 4, label = "PERMANOVA", hjust = 0, size = 3.3) +
    xlim(0, 1) + ylim(0.5, 4.5) +
    theme_void(base_size = 8) +
    theme(plot.margin = margin(1, 6, 1, 6))
}

permutation_plot <- function(label) {
  x <- permutations[permutations$Omics == label, ]
  fit <- models[models$Omics == label, ]
  stopifnot(nrow(x) == 501L, nrow(fit) == 1L)
  x <- x[x$Permutation > 0L, ]
  stopifnot(nrow(x) == fit$Permutations,
            isTRUE(all.equal(fit$Q2_p, (1 + sum(x$Q2 >= fit$Q2)) / (nrow(x) + 1))),
            isTRUE(all.equal(fit$R2Y_p, (1 + sum(x$R2Y >= fit$R2Y)) / (nrow(x) + 1))))
  long <- rbind(
    data.frame(value = x$Q2, measure = "Q2"),
    data.frame(value = x$R2Y, measure = "R2Y")
  )
  metrics <- c(Q2 = fit$Q2, R2Y = fit$R2Y)
  ggplot(long, aes(value, fill = measure)) +
    geom_histogram(bins = 29, colour = "white", linewidth = 0.15, alpha = 0.85,
                   position = "identity") +
    geom_vline(xintercept = unname(metrics), colour = c("#B78AAA", "#87A8B5"),
               linewidth = 0.5) +
    annotate("text", x = Inf, y = Inf,
             label = sprintf("Q2: %.3f, P = %.3f\nR2Y: %.3f, P = %.3f",
                             fit$Q2, fit$Q2_p, fit$R2Y, fit$R2Y_p),
             hjust = 1.05, vjust = 1.15, size = 2.6, fontface = "italic") +
    scale_fill_manual(values = c(Q2 = "#C49DB9", R2Y = "#98B6C0")) +
    labs(x = "Permutations", y = "Frequency") +
    theme_ordination()
}

main_pcoa <- ordination_plot(pcoa, "Multi-omic data", "PCoA", severity_colours,
                            show_legend = TRUE) +
  labs(title = "b   Multi-omic data")
main_left <- main_pcoa / permanova_plot("Multi-omic data") +
  plot_layout(heights = c(3.8, 1.25))

omics_order <- c("Untargeted metabolomics", "Targeted lipidomics", "Proteomics")
pls_plots <- lapply(omics_order, function(label)
  ordination_plot(plsda, label, "PLS-DA", binary_colours))
pls_plots[[1]] <- pls_plots[[1]] + labs(title = "c   Untargeted metabolomics (D = 481)")
pls_plots[[2]] <- pls_plots[[2]] + labs(title = "Widely targeted lipidomics (D = 1687)")
pls_plots[[3]] <- pls_plots[[3]] + labs(title = "Proteomics (D = 1135)")
pls_plots <- lapply(pls_plots, function(p)
  p + labs(subtitle = "Severe irAEs vs. non-severe irAEs") +
    theme(plot.subtitle = element_text(size = 7.5, colour = "#666666")))
main_right <- wrap_plots(pls_plots, nrow = 1) /
  wrap_plots(lapply(omics_order, permutation_plot), nrow = 1) +
  plot_layout(heights = c(3.8, 1.25))
save_source_pdf((main_left | main_right) + plot_layout(widths = c(1, 3)),
                "Figure_1bc.pdf", 15.8, 5.7)

supp_plots <- lapply(seq_along(omics_order), function(i) {
  label <- omics_order[i]
  panel <- c("d", "e", "f")[i]
  scatter <- ordination_plot(pcoa, label, "PCoA", severity_colours) +
    labs(title = paste(panel, if (label == "Targeted lipidomics")
      "Widely targeted lipidomics" else label))
  scatter / permanova_plot(label) + plot_layout(heights = c(3.8, 1.25))
})
save_source_pdf(wrap_plots(supp_plots, nrow = 1),
                "Supp_Figure_1def.pdf", 12.6, 5.0)
