source("./scripts/00_plot_helpers.R")
suppressPackageStartupMessages({
  library(ggforce)
  library(ggrepel)
  library(pheatmap)
})

source_file = "SourceData_01_basic_analysis.xlsx"
class_counts = read_source_sheet(source_file, "Class_counts")
feature_counts = read_source_sheet(source_file, "Comparable_features")
differential = read_source_sheet(source_file, "Differential")
feature_class = read_source_sheet(source_file, "Feature_class")
acyl = read_source_sheet(source_file, "Acyl_chain")
heatmap_long = read_source_sheet(source_file, "Top50_heatmap")

class_palette = c(
  "Amino acid and Its metabolites" = "#FF4165",
  "Organic acid and Its derivatives" = "#FFA89C",
  "Nucleotide and Its metabolites" = "#C8D9EF",
  "Benzene and substituted derivatives" = "#FFE5D2",
  "Heterocyclic compounds" = "#EEE2FA",
  "GP" = "#A587AD",
  "GL" = "#CED9FF",
  "SP" = "#FFD2B2",
  "FA" = "#E7F8FF",
  "ST" = "#B4ABD3",
  "Bile acids" = "#B4ABD3",
  "Others" = "#F5F6F8",
  "Secreted to blood" = "#6CC2E5",
  "Intracellular and membrane" = "#42BDB7",
  "Secreted to extracellular matrix" = "#D9E1EF",
  "Unclassified" = "#FFFFFF"
)

pie_plot = function(data, title, legend_position = "right") {
  x = data %>%
    arrange(Count) %>%
    mutate(percent = Count / sum(Count) * 100)
  x = bind_rows(
    x %>% filter(percent <= 5 | Class.I == "Others") %>%
      summarise(Class.I = "Others", Count = sum(Count), percent = sum(percent)),
    x %>% filter(percent > 5, Class.I != "Others")
  ) %>%
    mutate(
      cumsum = cumsum(percent),
      y = 1.5 * sin(2 * pi * (cumsum - percent / 2) / 100 + pi / 2),
      x = -1.5 * cos(2 * pi * (cumsum - percent / 2) / 100 + pi / 2)
    )

  ggplot() +
    geom_arc_bar(
      data = x,
      stat = "pie",
      aes(x0 = 0, y0 = 0, r0 = 0.5, r = 1.2, amount = percent, fill = Class.I),
      explode = 0.05
    ) +
    scale_fill_manual(values = class_palette, na.value = "#F5F6F8") +
    geom_text(data = x, aes(x, y, label = paste0(round(percent, 1), "%"))) +
    annotate("text", x = 0, y = 0, label = paste0(title, "\n(", sum(x$Count), ")")) +
    theme_void() +
    theme(legend.position = legend_position)
}

class_pies = lapply(unique(class_counts$Omics), function(omics_name)
  pie_plot(filter(class_counts, Omics == omics_name), omics_name,
           legend_position = "bottom") +
    guides(fill = guide_legend(ncol = 2, byrow = TRUE)) +
    theme(legend.text = element_text(size = 7),
          legend.key.size = grid::unit(0.28, "cm")))
save_source_pdf(wrap_plots(class_pies, nrow = 1),
                "Supp_Figure_1abc_1.pdf", 18, 6.5)

p_counts = lapply(unique(feature_counts$Omics), function(omics_name) {
  comparable_colour = c(
    "Polar metabolites" = "#f88da6",
    "Lipid metabolites" = "#88a4fa",
    "Proteins" = "#4dd0f9"
  )[[omics_name]]
  ggplot(filter(feature_counts, Omics == omics_name), aes(name, Count, fill = name)) +
    geom_col(colour = "black") +
    geom_text(aes(label = Count), vjust = 1.2) +
    scale_fill_manual(values = c(
      "Total" = "white", "Level 1" = "white",
      "With LipidMAP ID" = "white", "Identified" = "white",
      "Comparable" = comparable_colour
    )) +
    labs(x = NULL, y = ifelse(omics_name == "Proteins", "Number of proteins", "Number of metabolites")) +
    theme_source("none")
})
save_source_pdf(wrap_plots(p_counts), "Supp_Figure_1abc_2.pdf", 8, 3.5)

volcano_plot = function(x, colors) {
  ggplot(x, aes(log_FC, -log10(all_p_adj), size = -log10(all_p_adj), fill = Uni_group, colour = Uni_group, shape = VIP > 1)) +
    geom_hline(yintercept = -log10(0.05), linetype = "dotted") +
    geom_vline(xintercept = c(-log2(3 / 2), log2(3 / 2)), linetype = "dotted") +
    geom_point(alpha = 0.8) +
    geom_text_repel(data = filter(x, Uni_group != "Normal"), aes(label = Compounds), size = 3, max.overlaps = 8) +
    scale_shape_manual(values = c(4, 16)) +
    scale_fill_manual(values = c(Up = colors[1], Down = colors[2], Normal = "#c1c1c1")) +
    scale_colour_manual(values = c(Up = colors[1], Down = colors[2], Normal = "#c1c1c1")) +
    scale_size_continuous(range = c(0, 6)) +
    labs(x = "log2(Fold_change)", y = "-log10(FDR P)") +
    theme_source("top")
}

vip_plot = function(x, colors) {
  ggplot(x, aes(rank(-VIP), VIP, fill = Uni_group, colour = Uni_group, shape = VIP > 1)) +
    geom_hline(yintercept = 1, linetype = "dotted") +
    geom_vline(xintercept = sum(x$VIP > 1, na.rm = TRUE)) +
    geom_point(alpha = 0.7) +
    scale_shape_manual(values = c(4, 16)) +
    scale_fill_manual(values = c(Up = colors[1], Down = colors[2], Normal = "#c1c1c1")) +
    scale_colour_manual(values = c(Up = colors[1], Down = colors[2], Normal = "#c1c1c1")) +
    labs(x = "Rank of features", y = "VIP score") +
    theme_source("top")
}

omics_colors = list(
  "Polar metabolites" = c("#d01910", "#00599f"),
  "Lipid metabolites" = c("#ea6c59", "#1288a5"),
  "Proteins" = c("#ed3224", "#22a8d6")
)
pdf(file.path(reproduced_figure_root, "Figure_2ab_4b.pdf"), width = 6, height = 8)
for (omics_name in names(omics_colors)) {
  x = filter(differential, Omics == omics_name, Group == "Severe")
  print(volcano_plot(x, omics_colors[[omics_name]]) / vip_plot(x, omics_colors[[omics_name]]) + plot_layout(heights = c(3, 1)))
}
dev.off()

sig_class = differential %>%
  filter(Group == "Severe", VIP > 1, Uni_group != "Normal", Omics != "Proteins") %>%
  left_join(feature_class, by = c("Omics", "Meta"))
pdf(file.path(reproduced_figure_root, "Figure_2cd.pdf"), width = 12, height = 3.5)
for (direction in c("All", "Up", "Down")) {
  x = if (direction == "All") sig_class else filter(sig_class, Uni_group == direction)
  print(
    pie_plot(count(filter(x, Omics == "Polar metabolites"), Class.I, name = "Count"), "Polar metabolites") |
      pie_plot(count(filter(x, Omics == "Lipid metabolites"), Class.I, name = "Count"), "Lipid metabolites")
  )
}
dev.off()

acyl_plot = function(panel_name) {
  x = filter(acyl, Panel == panel_name)
  fc_limit = max(abs(x$log_FC), na.rm = TRUE)
  p_limit = min(x$all_p_adj, na.rm = TRUE)
  ggplot(x) +
    geom_point(aes(CN, DB), colour = "black", size = 1, alpha = 0.4) +
    geom_point(aes(CN, DB, size = -log10(all_p_adj), fill = log_FC), shape = 21, colour = "black") +
    scale_size_area(max_size = 6, limits = c(-log10(0.05), -log10(p_limit))) +
    scale_fill_gradient2(low = "#1c6bff", mid = "white", high = "#ff0f98", midpoint = 0, limits = c(-fc_limit, fc_limit), oob = scales::squish) +
    facet_wrap(~Class.II, scales = "free", ncol = 4) +
    theme_source("right")
}

save_source_pdf(
  acyl_plot("Polar_GP") / acyl_plot("Polar_non_GP") +
    plot_layout(heights = c(1, 1)),
  "Supp_Figure_2a.pdf", 11, 10
)
save_source_pdf(
  acyl_plot("Lipid_GP") / acyl_plot("Lipid_non_GP") +
    plot_layout(heights = c(1, 1)),
  "Supp_Figure_2b.pdf", 11, 19
)

pdf(file.path(reproduced_figure_root, "Figure_2ef.pdf"), width = 12, height = 12)
for (omics_name in c("Polar metabolites", "Lipid metabolites")) {
  x = filter(heatmap_long, Omics == omics_name)
  mat = x %>%
    select(Feature, Sample, Abundance) %>%
    pivot_wider(names_from = Sample, values_from = Abundance, values_fn = mean) %>%
    tibble::column_to_rownames("Feature") %>%
    as.matrix()
  annotation_row = x %>%
    distinct(Feature, Class.I) %>%
    tibble::column_to_rownames("Feature")
  colors = if (omics_name == "Polar metabolites") {
    colorRampPalette(c("#22a8d6", "white", "#ed3224"))(100)
  } else {
    colorRampPalette(c("#474e93", "white", "#fa812f"))(100)
  }
  pheatmap(mat, cluster_rows = TRUE, cluster_cols = FALSE, annotation_row = annotation_row, color = colors)
}
dev.off()
