source("./scripts/00_plot_helpers.R")
suppressPackageStartupMessages({
  library(gghalves)
  library(pheatmap)
})

source_file = "SourceData_self_validation.xlsx"
rank_scores = read_source_sheet(source_file, "Rank_scores")
coverage = read_source_sheet(source_file, "Signature_coverage")
jt = read_source_sheet(source_file, "JT_trend")
wilcox = read_source_sheet(source_file, "Severe_vs_nonsevere")
score_long = read_source_sheet(source_file, "Score_long")
performance = read_source_sheet(source_file, "Performance_forest")

score_levels = rev(c(
  "rank: Signed", "rank: Pos", "rank: Neg",
  "ssGSEA: Signed", "ssGSEA: Pos", "ssGSEA: Neg"
))

performance = performance %>%
  filter(cohort != "Validation Shanghai") %>%
  mutate(
    score_label = factor(score_label, levels = score_levels),
    cohort = factor(cohort, levels = c("Discovery", "Validation Harbin")),
    omics = factor(omics, levels = c("Metabolomics", "Lipidomics", "Proteomics"))
  )

forest_plot = function(metric, x_label) {
  ggplot(
    performance %>% filter(.data$metric == !!metric),
    aes(value, score_label, colour = method)
  ) +
    geom_errorbar(
      aes(xmin = lower, xmax = upper),
      orientation = "y",
      width = 0.18,
      linewidth = 0.7
    ) +
    geom_point(size = 2.2) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    scale_colour_manual(values = c(rank = "#2F6B9A", ssGSEA = "#C44E52")) +
    facet_grid(omics ~ cohort) +
    labs(x = x_label, y = NULL, colour = NULL) +
    theme_source("top")
}

save_source_pdf(
  forest_plot("AUROC", "AUROC (95% CI)") /
    forest_plot("AUPR", "AUPR (95% CI)"),
  "Figure_5e_3.pdf",
  10,
  12
)

score_long = score_long %>%
  filter(cohort != "Validation Shanghai") %>%
  mutate(
    Patient_stats = factor(Patient_stats, levels = c("Control", "Mild", "Severe")),
    cohort = factor(cohort, levels = c("Discovery", "Validation Harbin")),
    omics = factor(omics, levels = c("Metabolomics", "Lipidomics", "Proteomics")),
    score_name = factor(score_name, levels = c("SIGNED", "POS", "NEG"))
  )

score_distribution = function(method_name, y_label) {
  ggplot(
    score_long %>% filter(method == method_name),
    aes(Patient_stats, score, fill = Patient_stats, colour = Patient_stats)
  ) +
    geom_half_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.45) +
    geom_half_dotplot(fill = "white", size = 1) +
    scale_fill_manual(values = palette_severity, drop = FALSE) +
    scale_colour_manual(values = palette_severity, drop = FALSE) +
    facet_grid(cohort + score_name ~ omics, scales = "free_y") +
    labs(x = NULL, y = y_label) +
    theme_source("none")
}

save_source_pdf(
  score_distribution("rank", "Within-sample percentile-rank score") |
    score_distribution("ssGSEA", "Factor 1 ssGSEA score"),
  "Supp_Figure_13.pdf",
  12,
  10
)

test_result = bind_rows(
  jt %>% transmute(cohort, omics, method, score_name, test = "JT", FDR),
  wilcox %>% transmute(cohort, omics, method, score_name, test = "Wilcoxon", FDR)
) %>%
  mutate(
    row_label = paste(
      omics,
      method,
      recode(score_name, SIGNED = "Signed", POS = "Pos", NEG = "Neg"),
      sep = " | "
    ),
    significant = factor(
      FDR < 0.05,
      levels = c(FALSE, TRUE),
      labels = c("Not significant", "Significant")
    )
  )

test_plot = function(cohort_name) {
  plot_data = test_result %>%
    filter(cohort == cohort_name) %>%
    mutate(row_label = factor(row_label, levels = rev(unique(row_label))))

  ggplot(plot_data, aes(test, row_label)) +
    geom_point(
      aes(shape = significant, fill = test),
      colour = "black",
      size = 5,
      stroke = 0.8
    ) +
    scale_shape_manual(values = c("Not significant" = 4, "Significant" = 21)) +
    scale_fill_manual(values = c(JT = "#2F6B9A", Wilcoxon = "#C44E52")) +
    labs(x = NULL, y = NULL, title = cohort_name, shape = NULL, fill = NULL) +
    theme_source("right")
}

save_source_pdf(
  test_plot("Discovery") |
    test_plot("Validation Harbin"),
  "Figure_5e_2.pdf",
  10,
  8
)

score_heatmap_data = function(cohort_name) {
  heatmap_data = score_long %>%
    filter(cohort == cohort_name) %>%
    mutate(
      score_label = paste(
        omics,
        method,
        recode(score_name, SIGNED = "Signed", POS = "Pos", NEG = "Neg"),
        sep = " | "
      )
    )

  sample_order = heatmap_data %>%
    distinct(sample_id, Patient_stats) %>%
    arrange(Patient_stats, sample_id) %>%
    pull(sample_id)

  row_order = heatmap_data %>%
    distinct(omics, method, score_name, score_label) %>%
    arrange(omics, method, score_name) %>%
    pull(score_label)

  mat = heatmap_data %>%
    select(score_label, sample_id, score) %>%
    pivot_wider(names_from = sample_id, values_from = score) %>%
    tibble::column_to_rownames("score_label") %>%
    as.matrix()
  mat = mat[row_order, sample_order, drop = FALSE]
  mat = t(scale(t(mat)))

  annotation_col = heatmap_data %>%
    distinct(sample_id, Patient_stats) %>%
    arrange(match(sample_id, colnames(mat))) %>%
    tibble::column_to_rownames("sample_id")

  list(matrix = mat, annotation = annotation_col)
}

heatmap_cohorts = c("Discovery", "Validation Harbin")
heatmap_data = setNames(lapply(heatmap_cohorts, score_heatmap_data), heatmap_cohorts)
heatmap_limit = max(vapply(heatmap_data, function(x) max(abs(x$matrix), na.rm = TRUE), numeric(1)))
heatmap_colors = colorRampPalette(c("#3B4B68", "white", "#D84A4A"))(100)

score_heatmap = function(cohort_name) {
  x = heatmap_data[[cohort_name]]
  show_legend = cohort_name == "Validation Harbin"
  heatmap = pheatmap::pheatmap(
    x$matrix,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    annotation_col = x$annotation,
    annotation_colors = list(Patient_stats = palette_severity),
    annotation_names_col = show_legend,
    show_colnames = FALSE,
    show_rownames = show_legend,
    border_color = "white",
    color = heatmap_colors,
    breaks = seq(-heatmap_limit, heatmap_limit, length.out = length(heatmap_colors) + 1),
    main = paste0(cohort_name, " (n = ", ncol(x$matrix), ")"),
    fontsize_row = 8,
    legend = show_legend,
    annotation_legend = show_legend,
    silent = TRUE
  )
  patchwork::wrap_elements(full = heatmap$gtable)
}

save_source_pdf(
  score_heatmap("Discovery") + score_heatmap("Validation Harbin") +
    plot_layout(widths = c(47, 42)),
  "Figure_5e_1.pdf", 16.5, 7.5
)

detection = coverage %>%
  filter(cohort %in% c("Discovery", "Validation Harbin")) %>%
  pivot_longer(
    c(n_pos_detected, n_neg_detected),
    names_to = "score_name",
    values_to = "detected_number"
  ) %>%
  mutate(
    score_name = recode(
      score_name,
      n_pos_detected = "POS",
      n_neg_detected = "NEG"
    )
  )

p_detection = ggplot(
  detection,
  aes(factor(paste(omics, score_name), levels = as.vector(t(outer(
    c("Metabolomics", "Lipidomics", "Proteomics"), c("POS", "NEG"), paste
  )))), detected_number, fill = cohort)
) +
  geom_col(position = position_dodge(width = 0.8), width = 0.72) +
  geom_text(
    aes(label = detected_number),
    position = position_dodge(width = 0.8),
    vjust = -0.25,
    size = 3.2
  ) +
  annotate("segment", x = 0.58, xend = 2.42, y = -2, yend = -2,
           colour = palette_omics[["Metabolomics"]], linewidth = 1) +
  annotate("segment", x = 2.58, xend = 4.42, y = -2, yend = -2,
           colour = palette_omics[["Lipidomics"]], linewidth = 1) +
  annotate("segment", x = 4.58, xend = 6.42, y = -2, yend = -2,
           colour = palette_omics[["Proteomics"]], linewidth = 1) +
  annotate("text", x = c(1.5, 3.5, 5.5), y = -9,
           label = c("Metabolomics", "Lipidomics", "Proteomics"), size = 3) +
  scale_x_discrete(labels = rep(c("Pos", "Neg"), 3)) +
  scale_y_continuous(breaks = seq(0, 80, 20), expand = expansion(mult = c(0, 0.04))) +
  scale_fill_manual(values = c(Discovery = "#C8BFA5", `Validation Harbin` = "#A67B48"),
                    labels = c("Discovery (n = 47)", "Validation (n = 18)")) +
  coord_cartesian(ylim = c(0, 80), clip = "off") +
  labs(x = NULL, y = "Number of detected features", fill = NULL,
       title = "MOFA Factor 1 panel coverage in cohorts") +
  theme_source("top") +
  theme(plot.margin = margin(6, 8, 42, 8),
        axis.text.x = element_text(angle = 35, hjust = 1))

save_source_pdf(
  p_detection,
  "Supp_Figure_12c.pdf",
  7.5,
  4.5
)
