source("./scripts/00_plot_helpers.R", encoding = "UTF-8")
suppressPackageStartupMessages(library(pheatmap))

score_names = c(
  "Factor1_SIGNED_UCell", "Factor1_POS_UCell", "Factor1_NEG_UCell",
  "Factor3_SIGNED_UCell", "Factor3_POS_UCell", "Factor3_NEG_UCell",
  "HALLMARK_MTORC1_SIGNALING_UCell", "HALLMARK_IL6_JAK_STAT3_SIGNALING_UCell",
  "HALLMARK_INFLAMMATORY_RESPONSE_UCell", "HALLMARK_INTERFERON_GAMMA_RESPONSE_UCell",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB_UCell", "KEGG_ARGININE_BIOSYNTHESIS_UCell",
  "KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION_UCell"
)
heatmap_score_names = c(
  "KEGG_ARGININE_BIOSYNTHESIS_UCell",
  "Factor1_SIGNED_UCell", "Factor1_POS_UCell", "Factor1_NEG_UCell",
  "HALLMARK_MTORC1_SIGNALING_UCell", "KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION_UCell",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB_UCell", "HALLMARK_IL6_JAK_STAT3_SIGNALING_UCell",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE_UCell", "HALLMARK_INFLAMMATORY_RESPONSE_UCell"
)
heatmap_score_labels = c(
  "Arginine biosynthesis", "Factor 1: SIGNED", "Factor 1: POS", "Factor 1: NEG",
  "mTORC1 signaling", "Antigen processing and presentation",
  "TNFA signaling via NFKB", "IL6 JAK STAT3 signaling",
  "Interferon gamma response", "Inflammatory response"
)
l1_colors = c(
  B = "#D7BC90", `CD4 T` = "#F2D009", `CD8 T` = "#F99B0E", NK = "#92AA00",
  DC = "#3288D1", Mono = "#00B8E2", `CD8 T/NK mixed` = "#F8756B",
  `NK/CD4 T mixed` = "#AF84DE", `CD4 T/NK mixed` = "#C254DD",
  `NK/CD T mixed` = "#BEBEBE", `other/Mono mixed` = "darkgrey",
  `other T` = "#D3D3D3", other = "#000000"
)

median_heatmap = function(score, clusters, timepoints, title, show_legend = TRUE) {
  mat = score %>%
    filter(cluster %in% clusters, timepoint %in% timepoints) %>%
    mutate(timepoint = factor(timepoint, levels = timepoints)) %>%
    select(biological_sample_id, cluster, timepoint, all_of(heatmap_score_names)) %>%
    pivot_longer(all_of(heatmap_score_names), names_to = "score_name", values_to = "score") %>%
    group_by(cluster, timepoint, score_name) %>% summarise(score = median(score, na.rm = TRUE), .groups = "drop") %>%
    group_by(cluster, score_name) %>% mutate(score = as.numeric(scale(score))) %>% ungroup() %>%
    arrange(timepoint, suppressWarnings(as.numeric(cluster))) %>%
    mutate(column = paste0(timepoint, "_", cluster)) %>%
    select(score_name, column, score) %>% pivot_wider(names_from = column, values_from = score) %>% as.data.frame()
  rownames(mat) = mat$score_name
  mat$score_name = NULL
  mat = as.matrix(mat[heatmap_score_names, , drop = FALSE])
  rownames(mat) = heatmap_score_labels
  heatmap = pheatmap::pheatmap(
    mat, cluster_cols = FALSE, cluster_rows = FALSE, border_color = "white",
    color = colorRampPalette(c("#A1A3A6", "white", "#FFD04B"))(100),
    breaks = seq(-1.2, 1.2, length.out = 101), legend_breaks = c(-1, 0, 1),
    legend = show_legend, angle_col = 90, cellwidth = 35, cellheight = 23,
    fontsize_row = 8, fontsize_col = 7,
    main = title, silent = TRUE
  )
  patchwork::wrap_elements(full = heatmap$gtable)
}

score_trajectory = function(score, clusters, timepoints, score_name) {
  x = score %>%
    filter(cluster %in% clusters, timepoint %in% timepoints, !is.na(.data[[score_name]])) %>%
    transmute(patient_id, cluster, timepoint = factor(timepoint, levels = timepoints), score = .data[[score_name]])
  offsets = x %>% distinct(patient_id) %>% arrange(patient_id) %>% mutate(offset = seq(-0.12, 0.12, length.out = n()))
  x = x %>% left_join(offsets, by = "patient_id") %>% mutate(x_position = as.numeric(timepoint) + offset)
  paired = x %>% arrange(patient_id, cluster, timepoint) %>% group_by(patient_id, cluster) %>%
    mutate(xend = lead(x_position), yend = lead(score), next_timepoint = lead(timepoint)) %>%
    filter(as.integer(next_timepoint) - as.integer(timepoint) == 1) %>% ungroup()
  med = x %>% group_by(cluster, timepoint) %>% summarise(score = median(score), .groups = "drop") %>%
    mutate(x_position = as.numeric(timepoint))
  highlight = if ("post_steroid" %in% timepoints) match("post_steroid", timepoints) else match("TOL", timepoints)
  second_line = paired %>% filter(as.character(next_timepoint) == "post_2nd_line_tx")
  ggplot() +
    annotate("rect", xmin = highlight - 0.32, xmax = highlight + 0.32,
             ymin = -Inf, ymax = Inf,
             fill = if ("post_steroid" %in% timepoints) "#D9DBFF" else "#FBE8C9", alpha = 0.35) +
    geom_segment(data = paired, aes(x_position, score, xend = xend, yend = yend), colour = "grey65", linewidth = 0.4, alpha = 0.6) +
    geom_segment(data = second_line, aes(x_position, score, xend = xend, yend = yend),
                 colour = "#4F61E8", linewidth = 0.55, alpha = 0.8) +
    geom_point(data = x, aes(x_position, score), alpha = 0.5, size = 1.4) +
    geom_line(data = med, aes(x_position, score, group = cluster), colour = "#CB2957", linewidth = 0.8) +
    geom_point(data = med, aes(x_position, score), shape = 21, fill = "white", colour = "#CB2957", size = 2.5) +
    scale_x_continuous(breaks = seq_along(timepoints), labels = timepoints) +
    facet_wrap(~cluster, scales = "free_y", ncol = length(clusters),
               labeller = labeller(cluster = function(z) paste("Cluster:", z))) +
    labs(x = NULL, y = score_name) + theme_source("none", 8) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
}

signature_plot = function(tests, score_filter, cluster_order) {
  tests %>% filter(score_filter(score_name)) %>%
    mutate(cluster = factor(cluster, levels = cluster_order), Significant = FDR < 0.05,
           FDR_plot = pmax(FDR, .Machine$double.xmin)) %>%
    ggplot(aes(cluster, score_name)) +
    geom_point(aes(size = -log10(FDR_plot), fill = median_difference, shape = Significant)) +
    scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 4)) +
    scale_fill_gradient2(low = "#1D2128", mid = "white", high = "#FFBF00", midpoint = 0) +
    facet_wrap(~comparison, scales = "free_y", ncol = 1) + labs(x = NULL, y = NULL) + theme_source("top", 8)
}

build_cohort = function(file_name, cohort_title, clusters, main_timepoints, all_timepoints,
                         heatmap_legend = TRUE) {
  score = read_source_sheet(file_name, "Score_metadata")
  l1 = read_source_sheet(file_name, "Cluster_l1_composition")
  sample_comp = read_source_sheet(file_name, "Sample_composition")
  tests = read_source_sheet(file_name, "Wilcoxon_tests")
  cluster_order = l1 %>% group_by(cluster) %>% slice_max(cell_fraction, n = 1, with_ties = FALSE) %>%
    ungroup() %>% arrange(celltype_reference_l1, suppressWarnings(as.numeric(cluster))) %>% pull(cluster) %>% as.character()

  p_l1 = l1 %>% mutate(cluster = factor(cluster, levels = cluster_order)) %>%
    ggplot(aes(cluster, celltype_reference_l1, size = cell_fraction, fill = log10(cell_count))) +
    geom_point(shape = 21, colour = "grey35", stroke = 0.25) + scale_size_continuous(range = c(0.2, 8), limits = c(0, 1)) +
    scale_fill_gradient(low = "#F3F3F3", high = "#FF9E20") +
    labs(title = cohort_title, x = NULL, y = "Azimuth reference level 1") +
    theme_source("top")

  p_comp = sample_comp %>% arrange(desc(condition), timepoint, biological_sample_id) %>%
    mutate(biological_sample_id = factor(biological_sample_id, levels = unique(biological_sample_id))) %>%
    ggplot(aes(biological_sample_id, cell_fraction, fill = celltype_l1_final)) + geom_col(width = 0.85) +
    scale_fill_manual(values = l1_colors, limits = names(l1_colors), drop = FALSE) +
    guides(fill = guide_legend(ncol = 2)) +
    labs(title = cohort_title, x = NULL, y = "Cell fraction", fill = NULL) + theme_source("right") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5))

  p_factor1 = signature_plot(tests, function(x) grepl("UCell", x) & grepl("Factor1", x), cluster_order)
  p_factor3 = signature_plot(tests, function(x) grepl("UCell", x) & grepl("Factor3", x), cluster_order)
  p_pathway = signature_plot(tests, function(x) x %in% score_names[7:13], cluster_order)
  list(
    l1 = p_l1, composition = p_comp,
    factor1 = p_factor1 + labs(title = cohort_title),
    factor3 = p_factor3 + labs(title = cohort_title),
    pathway = p_pathway + labs(title = cohort_title),
    heatmap = median_heatmap(score, clusters, main_timepoints, cohort_title, heatmap_legend),
    signed = score_trajectory(score, clusters, all_timepoints, "Factor1_SIGNED_UCell") +
      labs(title = cohort_title, y = "Factor 1 signed UCell score"),
    inflammation = score_trajectory(score, clusters, all_timepoints,
                                    "HALLMARK_INFLAMMATORY_RESPONSE_UCell") +
      labs(y = "Inflammatory-response UCell score"),
    comparisons = dplyr::n_distinct(tests$comparison)
  )
}

myocarditis = build_cohort(
  "SourceData_scRNA_myocarditis.xlsx", "Blum et al. | ICI myocarditis", c(0, 4, 7, 8),
  c("irAE_control", "pre_steroid", "post_steroid"),
  c("pre_ici", "irAE_control", "pre_steroid", "post_steroid", "post_2nd_line_tx", "off_is")
)
liver = build_cohort(
  "SourceData_scRNA_liver_injury.xlsx", "Ji et al. | ICI liver injury", c(0, 6),
  c("AC", "TOL", "FU1"), c("BC", "AC", "TOL", "FU1"), heatmap_legend = FALSE
)

save_source_pdf(
  (myocarditis$composition + guides(fill = "none")) / liver$composition +
    plot_layout(heights = c(1, 1)),
  "Supp_Figure_14cf.pdf", 16, 10
)
save_source_pdf(
  myocarditis$l1 / liver$l1 +
    plot_layout(heights = c(1, 1), guides = "collect") & theme(legend.position = "right"),
  "Supp_Figure_14be.pdf", 13, 11
)
save_source_pdf(
  myocarditis$heatmap + liver$heatmap + plot_layout(widths = c(2.1, 1)),
  "Figure_6cf.pdf", 15, 4.5
)
save_source_pdf(
  (myocarditis$signed + liver$signed + plot_layout(widths = c(2, 1))) /
    (myocarditis$inflammation + liver$inflammation + plot_layout(widths = c(2, 1))),
  "Figure_6gh.pdf", 20, 11
)
save_source_pdf(
  myocarditis$pathway / liver$pathway +
    plot_layout(heights = c(myocarditis$comparisons, liver$comparisons)),
  "Supp_Figure_16.pdf", 13, 19
)
save_source_pdf(
  myocarditis$factor1 / liver$factor1 +
    plot_layout(heights = c(myocarditis$comparisons, liver$comparisons)),
  "Figure_6be.pdf", 12, 16
)
save_source_pdf(
  myocarditis$factor3 / liver$factor3 +
    plot_layout(heights = c(myocarditis$comparisons, liver$comparisons)),
  "Supp_Figure_15.pdf", 9.5, 16
)
