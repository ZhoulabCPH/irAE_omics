source("./scripts/00_plot_helpers.R", encoding = "UTF-8")
suppressPackageStartupMessages({
  library(eulerr)
  library(pheatmap)
  library(ggrepel)
  library(gghalves)
  library(ggpubr)
  library(ggcorrplot2)
})

source_file = "SourceData_03_mofa.xlsx"
read_mofa = function(sheet) read_source_sheet(source_file, sheet)
write_multipage = function(file_name, width, height, expressions) {
  grDevices::cairo_pdf(file.path(reproduced_figure_root, file_name), width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (x in expressions) print(x)
}

variance = read_mofa("K_variance")
plot_k_selection = function(model_type, file_name) {
  per_factor = variance %>%
    filter(model_type == !!model_type, statistic == "per_factor") %>%
    pivot_longer(c(metabolites, lipids, proteins), names_to = "view", values_to = "value") %>%
    group_by(k, Factor) %>% slice_max(value, n = 1, with_ties = FALSE) %>% ungroup()
  total = variance %>%
    filter(model_type == !!model_type, statistic == "total") %>%
    pivot_longer(c(metabolites, lipids, proteins), names_to = "view", values_to = "value")
  p1 = ggplot(per_factor, aes(factor(Factor, levels = paste0("Factor", 1:10)), k,
                              size = value > 5, colour = value, shape = view)) +
    geom_point() + scale_colour_gradientn(colours = c("#D6D4E8", "#8F8AC0", "#F62F63")) +
    scale_y_continuous(breaks = 4:10) + labs(x = NULL, y = "K") + theme_source("top")
  p2 = ggplot(total, aes(factor(k, levels = rev(sort(unique(k)))), value, fill = value)) +
    geom_col() + coord_flip() +
    facet_wrap(~view, ncol = 3) + scale_fill_gradientn(colours = c("#D6D4E8", "#8F8AC0", "#F62F63")) +
    labs(x = "K", y = "Variance explained (%)") + theme_source("top")
  save_source_pdf(p1 + p2 + plot_layout(widths = c(2, 1)), file_name, 9, 4)
}
plot_k_selection("Refined", "Supp_Figure_7b.pdf")

radar = read_mofa("Radar_membership")
radar_sets = split(radar$Feature, radar$Set)
variance_total = variance %>% filter(k == 7, statistic == "total") %>%
  pivot_longer(c(metabolites, lipids, proteins), names_to = "View", values_to = "Variance")
p_radar = ggplot(variance_total, aes(View, Variance, fill = model_type)) +
  geom_col(position = "dodge", width = 0.7) +
  geom_text(aes(label = sprintf("%.1f", Variance)), position = position_dodge(width = 0.7),
            vjust = -0.25, size = 2.8) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  scale_fill_manual(values = c(Refined = "#8F8AC0", Unrefined = "#F62F63")) +
  labs(x = NULL, y = "Variance explained (%)") + theme_source("top")
grDevices::cairo_pdf(file.path(reproduced_figure_root, "Supp_Figure_7ac.pdf"), 5, 4.5)
print(plot(eulerr::euler(radar_sets, shape = "circle"), quantities = TRUE, edges = list(col = "black")))
print(p_radar)
grDevices::dev.off()

scores = read_mofa("Factor_scores")
elbo = read_mofa("Training_ELBO")
score_mat = as.matrix(scores[, grep("^Factor", names(scores))])
p_elbo = ggplot(elbo, aes(Iteration, abs(ELBO) / 1e6)) + geom_point(colour = "#8F8AC0", size = 1) +
  labs(y = expression(abs(ELBO)/10^6)) + theme_source("none")
factor_corr = cor(score_mat)
factor_corr_colours = colorRampPalette(c("#f5f5f5", "#000077"))(100)
p_cor_mixed = ggcorrplot2::ggcorrplot.mixed(
  factor_corr, upper = "circle", lower = "number", col = factor_corr_colours
) + theme(plot.margin = margin(5, 8, 5, 24))
p_cor_upper = ggcorrplot2::ggcorrplot(
  factor_corr, type = "upper", col = factor_corr_colours
)
save_source_pdf(
  p_elbo + p_cor_mixed + p_cor_upper + plot_layout(widths = c(1, 1, 1)),
  "Supp_Figure_7de.pdf", 14, 4.5
)

clinical = read_mofa("Clinical_factor")
variance_k7 = variance %>% filter(model_type == "Refined", k == 7, statistic == "per_factor") %>%
  pivot_longer(c(metabolites, lipids, proteins), names_to = "View", values_to = "Variance")
p_variance = ggplot(variance_k7, aes(View, Factor, size = Variance > 5, fill = Variance)) +
  geom_point(shape = 21) + scale_size_manual(values = c(`TRUE` = 4, `FALSE` = 1)) +
  scale_fill_gradientn(colours = c("#D6D4E8", "#8F8AC0", "#F62F63")) +
  labs(x = NULL, y = NULL) + theme_source("top")

clinical_test = function(data, variable, type) {
  bind_rows(lapply(split(data, data$Factor), function(x) {
    if (type == "continuous") {
      test = cor.test(x$Score, x[[variable]], method = "pearson")
      p = test$p.value
    } else if (type == "multi") {
      p = kruskal.test(x$Score ~ x[[variable]])$p.value
    } else {
      group = switch(
        variable,
        Patient_stats = x$Patient_stats == "Severe",
        Cardiovascular = x$Cardiovascular == "High",
        Liver = x$Liver == "High",
        Lung = x$Lung == "High",
        Skin = x$Skin == "High",
        Stage = x$Stage == "IV",
        x[[variable]]
      )
      p = wilcox.test(x$Score ~ group, exact = TRUE)$p.value
    }
    data.frame(Factor = x$Factor[1], Confounder = variable, p = p)
  }))
}
clinical_results = bind_rows(
  clinical_test(clinical, "Patient_stats", "binary") %>% mutate(Confounder = "Clinical_subtype"),
  clinical_test(clinical, "Sex", "binary"),
  clinical_test(clinical, "Stage", "binary") %>% mutate(Confounder = "Stage_IV"),
  clinical_test(clinical, "Lung_cancer", "binary"),
  clinical_test(clinical, "Cardiovascular", "binary") %>% mutate(Confounder = "Cardiovascular_High"),
  clinical_test(clinical, "Liver", "binary") %>% mutate(Confounder = "Liver_High"),
  clinical_test(clinical, "Lung", "binary") %>% mutate(Confounder = "Lung_High"),
  clinical_test(clinical, "Skin", "binary") %>% mutate(Confounder = "Skin_High"),
  clinical_test(clinical, "Age", "continuous"),
  clinical_test(clinical, "BMI", "continuous")
) %>%
  group_by(Confounder) %>% mutate(p_adj = p.adjust(p, method = "fdr")) %>% ungroup() %>%
  mutate(Confounder = factor(Confounder, levels = c(
    "Clinical_subtype", "Cardiovascular_High", "Liver_High", "Lung_High", "Skin_High",
    "Age", "BMI", "Sex", "Stage_IV", "Lung_cancer"
  )))
p_clinical_test = ggplot(clinical_results, aes(Confounder, Factor, fill = -log10(p_adj), shape = p_adj < 0.05)) +
  geom_point(size = 4) + scale_shape_manual(values = c(`TRUE` = 22, `FALSE` = 4)) +
  scale_fill_gradientn(colours = c("#D6D4E8", "#8F8AC0", "#F62F63")) + theme_source("top") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

factor_boxplot = function(variable) {
  x = clinical %>% mutate(group = if (variable == "irAEs_stats") .data[[variable]] %in% c("Severe irAE", "High") else .data[[variable]] == "High")
  ggplot(x, aes(Factor, Score, colour = group, group = interaction(Factor, group))) +
    geom_half_boxplot(outlier.shape = NA) + geom_half_dotplot(fill = "white") +
    stat_compare_means(aes(group = group), method = "wilcox.test", method.args = list(exact = TRUE), label = "p.format", size = 3) +
    scale_colour_manual(values = c(`TRUE` = "#E23D24", `FALSE` = "#AB89B2")) +
    facet_wrap(~Factor, scales = "free", ncol = 4) + theme_source("none")
}
p_factor1_organs = clinical %>% filter(Factor == "Factor1") %>%
  pivot_longer(c(Cardiovascular, Liver, Lung, Skin), names_to = "Confounder", values_to = "Class") %>%
  mutate(group = Class %in% c("Severe irAE", "High")) %>%
  ggplot(aes(Confounder, Score, colour = group, group = interaction(Confounder, group))) +
  geom_half_boxplot(outlier.shape = NA) + geom_half_dotplot(fill = "white") +
  stat_compare_means(aes(group = group), method = "wilcox.test", method.args = list(exact = TRUE), label = "p.format", size = 3) +
  scale_colour_manual(values = c(`TRUE` = "#E23D24", `FALSE` = "#AB89B2")) +
  facet_wrap(~Confounder, scales = "free", ncol = 2) + theme_source("none")

figure_5a_1 = p_variance + p_clinical_test +
  plot_layout(widths = c(1, 3), guides = "collect") & theme(legend.position = "bottom")
save_source_pdf(figure_5a_1, "Figure_5a_1.pdf", 12.5, 6)
save_source_pdf(p_factor1_organs + factor_boxplot("irAEs_stats") + plot_layout(widths = c(1, 2)),
                "Supp_Figure_8.pdf", 10, 4)

loadings = read_mofa("Loadings")
loading_matrix = function(view, values = "Loading") {
  x = loadings %>% filter(View == view) %>% select(Feature, Factor, all_of(values)) %>%
    pivot_wider(names_from = Factor, values_from = all_of(values)) %>% as.data.frame()
  rownames(x) = x$Feature
  as.matrix(x[, grep("^Factor", names(x)), drop = FALSE])
}
grDevices::cairo_pdf(file.path(reproduced_figure_root, "Supp_Figure_7f.pdf"), 8, 4)
for (view in c("metabolites", "lipids", "proteins")) {
  heat <- pheatmap(t(loading_matrix(view)), cluster_rows = FALSE,
                   show_colnames = FALSE, silent = TRUE,
                   color = colorRampPalette(c("#474E93", "#D4E7F2", "white", "#FFEEE7", "#FA812F"))(100),
                   main = view)
  grid::grid.newpage()
  grid::grid.draw(heat$gtable)
}
grDevices::dev.off()

top1_features = unique(loadings$Feature[loadings$Top1p])
top1 = loadings %>% filter(Feature %in% top1_features) %>%
  mutate(View = factor(View, levels = c("metabolites", "proteins", "lipids"))) %>%
  arrange(View, Feature) %>% select(Feature, View, Factor, Top1p) %>%
  pivot_wider(names_from = Factor, values_from = Top1p)
top1_mat = t(as.matrix(top1[, grep("^Factor", names(top1))]) * 1)
colnames(top1_mat) = top1$Feature
ann_col = data.frame(View = top1$View, row.names = top1$Feature)
grDevices::cairo_pdf(file.path(reproduced_figure_root, "Figure_5a_2.pdf"), 8, 4)
top1_heatmap = pheatmap(top1_mat, cluster_rows = FALSE, cluster_cols = FALSE, show_colnames = FALSE,
         annotation_col = ann_col,
         annotation_colors = list(View = c(metabolites = "#FEC9D3", lipids = "#CEC6F0", proteins = "#8EC1D6")),
         color = c("white", "#263141"), breaks = c(-0.5, 0.5, 1.5),
         legend_breaks = c(0, 1), legend_labels = c("Not selected", "Top 1%"), silent = TRUE)
grid::grid.newpage()
grid::grid.draw(top1_heatmap$gtable)
grDevices::dev.off()

top_counts = loadings %>% filter(Top1p) %>% count(Factor, View, name = "n")
p_count = ggplot(top_counts, aes(Factor, n, fill = View)) + geom_col() + coord_flip() +
  scale_fill_manual(values = c(metabolites = "#FEC9D3", lipids = "#CEC6F0", proteins = "#8EC1D6")) +
  theme_source("right")
p_count_view = p_count + facet_wrap(~View)
save_source_pdf(p_count + p_count_view + plot_layout(widths = c(1, 2)), "Figure_5a_3.pdf", 8, 4)

tm_top = read_mofa("TM_top_pathway") %>% mutate(Direction = (DA_Up - DA_Down) / hits_in_topology)
lipid_top = read_mofa("Lipid_top_pathway") %>% mutate(Direction = (DA_Up - DA_Down) / hits_in_topology)
protein_top = read_mofa("Protein_top_pathway") %>%
  mutate(Factor = sub("_.*", "", name), Threshold = factor(sub("^[^_]+_", "", name), levels = c("Top1p", "Top2p", "Top5p")))
qea_top_plot = function(x) {
  ggplot(x, aes(Factor, factor(name, levels = unique(name)), size = DA_Up + DA_Down, fill = Direction)) +
    geom_point(colour = "black", shape = 22, alpha = 0.8) +
    scale_fill_gradient2(low = "#212B50", mid = "#F1F5F9", high = "#FF506E") +
    facet_wrap(~Threshold, ncol = 5) + labs(x = NULL, y = NULL) + theme_source("top", 8)
}
p_tm = qea_top_plot(tm_top)
p_lipid = qea_top_plot(lipid_top)
p_protein = protein_top %>%
  filter(ONTOLOGY == "KEGG", p.adjust < 0.05, category %in% c("Organismal Systems", "Metabolism", "Human Diseases"),
         Factor %in% c("Factor1", "Factor2", "Factor3", "Factor5")) %>%
  ggplot(aes(Factor, factor(Description, levels = unique(Description)), size = FoldEnrichment, fill = -log10(p.adjust))) +
  geom_point(shape = 21) + scale_fill_gradientn(colours = colorRampPalette(c("#F1F5F9", "#405777"))(20)) +
  facet_wrap(~Threshold, ncol = 5) + labs(x = NULL, y = NULL) + theme_source("top", 8)
go_top_plot = function(ontology) {
  selected = protein_top %>% filter(ONTOLOGY == ontology, p.adjust < 0.05, Factor %in% c("Factor1", "Factor2", "Factor3", "Factor5")) %>%
    group_by(name) %>% slice_min(p.adjust, n = 5) %>% pull(Description) %>% unique()
  protein_top %>%
    filter(ONTOLOGY == ontology, p.adjust < 0.05, Description %in% selected,
           Factor %in% c("Factor1", "Factor2", "Factor3", "Factor5"), Threshold %in% c("Top1p", "Top2p")) %>%
    ggplot(aes(Factor, factor(Description, levels = unique(Description)), size = -log10(p.adjust), fill = -log10(p.adjust))) +
    geom_point(shape = 21) + scale_fill_gradientn(colours = colorRampPalette(c("#F1F5F9", "#405777"))(20)) +
    facet_wrap(~Threshold, ncol = 5) + labs(x = NULL, y = NULL) + theme_source("top", 8)
}
save_source_pdf(
  p_tm / p_lipid + plot_layout(heights = c(3, 1.2)),
  "Figure_5cd.pdf", 6.8, 10
)

qea_plot = function(sheet, title) {
  x = read_mofa(sheet) %>% mutate(Direction = (DA_Up - DA_Down) / hits_in_topology)
  ggplot(x, aes(Group, name, size = DA_Up + DA_Down, fill = Direction)) + geom_point(shape = 22) +
    scale_fill_gradient2(low = "#76ABAE", mid = "white", high = "#DA4848") +
    labs(x = NULL, y = NULL, title = title) + theme_source("right", 8)
}
save_source_pdf(qea_plot("TM_QEA_factors", "Metabolomics") /
                  qea_plot("Lipid_QEA_factors", "Lipidomics") + plot_layout(heights = c(3, 1.2)),
                "Supp_Figure_9cd.pdf", 7.2, 12)

gsea_plot = function(sheet, title) {
  x = read_mofa(sheet) %>% filter(p.adjust < 0.05)
  ggplot(x, aes(name, Description, size = -log10(p.adjust), fill = NES)) + geom_point(shape = 22) +
    scale_fill_gradient2(low = "#76ABAE", mid = "white", high = "#DA4848") +
    labs(x = NULL, y = NULL, title = title) + theme_source("right", 8)
}
save_source_pdf(gsea_plot("Hallmark_GSEA_factors", "Hallmark") /
                  gsea_plot("KEGG_GSEA_factors", "KEGG metabolic") + plot_layout(heights = c(1.4, 1)),
                "Supp_Figure_9ab.pdf", 8.3, 9)
save_source_pdf(gsea_plot("ImmProt_GSEA_factors", "ImmProt"), "Figure_5b.pdf", 8.5, 12)

immprot = read_mofa("ImmProt_GSEA_factors") %>% filter(p.adjust < 0.05) %>%
  separate_rows(core_enrichment, sep = "/") %>% mutate(Hit = 1, Col = paste(name, core_enrichment, sep = " | "))
hit = immprot %>% distinct(Description, Col, Hit) %>% pivot_wider(names_from = Col, values_from = Hit, values_fill = 0) %>% as.data.frame()
rownames(hit) = hit$Description
hit$Description = NULL
pheatmap::pheatmap(as.matrix(hit), color = c("white", "#DA4848"), show_colnames = FALSE,
                   filename = file.path(reproduced_figure_root, "Supp_Figure_10a.pdf"),
                   width = 11, height = 8.5)

loading_markers = read_mofa("Loading_markers")
protein_loadings = loadings %>% filter(View == "proteins", Factor %in% c("Factor1", "Factor2", "Factor3", "Factor5")) %>%
  mutate(Loading = ifelse(Factor == "Factor3", -Loading, Loading)) %>%
  group_by(Factor) %>% mutate(Plot_rank = rank(-Loading)) %>% ungroup()
marker_intersection = function(panels) {
  sets = lapply(panels, function(x) loading_markers$Feature[loading_markers$Panel == x])
  Reduce(intersect, sets)
}
loading_scatter = function(features, title) {
  x = protein_loadings %>% mutate(Marked = ifelse(Feature %in% features, "Hit", "Not_Hit"))
  ggplot(x, aes(Plot_rank, Loading)) + geom_point(aes(colour = Marked), shape = 16) +
    scale_colour_manual(values = c(Hit = "#FF506E", Not_Hit = "#acacac")) +
    geom_text_repel(data = x %>% filter(Marked == "Hit"), aes(label = Feature), size = 1) +
    facet_wrap(~Factor, scales = "free", ncol = 4) + labs(x = "rank", title = title) +
    theme_classic() + theme(legend.position = "none", strip.background = element_blank())
}
immprot_groups = list(
  `Immune response` = c("ImmProt_Interleukin_1", "ImmProt_Class_I_MHC", "ImmProt_TNFR2_NF_kB"),
  `Humoral immune response` = c("ImmProt_Complement_activation", "ImmProt_Humoral_immune_response", "ImmProt_Complement"),
  `Neutrophil & Leukocyte` = c("ImmProt_Myeloid_leukocyte", "ImmProt_Cell_activation", "ImmProt_Leukocyte_activation")
)
write_multipage(
  "Supp_Figure_10b.pdf", 16.67, 4.5,
  lapply(names(immprot_groups), function(x) loading_scatter(marker_intersection(immprot_groups[[x]]), x))
)
metabolic_groups = list(
  `Arginine biosynthesis` = "hsa00220_protein",
  `Cysteine and methionine metabolism` = "hsa00270_protein",
  MTORC1_SIGNALING = "HALLMARK_MTORC1_SIGNALING"
)
write_multipage(
  "Supp_Figure_11a.pdf", 16.67, 4.5,
  lapply(names(metabolic_groups), function(x) {
    features = loading_markers$Feature[loading_markers$Panel == metabolic_groups[[x]]]
    loading_scatter(features, x)
  })
)

factor125 = read_mofa("Factor125_membership")
grDevices::cairo_pdf(file.path(reproduced_figure_root, "Supp_Figure_11b_1.pdf"), 5.5, 5)
for (view in c("metabolites", "lipids")) {
  sets = split(factor125$Feature[factor125$View == view], factor125$Set[factor125$View == view])
  print(plot(eulerr::euler(sets, shape = "circle"),
             quantities = list(type = "counts", cex = 0.75), labels = list(cex = 0.65),
             fills = list(fill = NA), edges = list(col = "black"), main = view))
}
grDevices::dev.off()

factor125_abundance = read_mofa("Factor125_abundance")
factor125_loading = read_mofa("Factor125_loading")
factor125_loading = factor125_loading %>%
  filter(View %in% c("metabolites", "lipids")) %>%
  mutate(
    Group = paste(View, Factor, sep = " · "),
    Group = factor(Group, levels = c(
      "metabolites · Factor1", "metabolites · Factor5",
      "lipids · Factor1", "lipids · Factor2"
    ))
  ) %>%
  arrange(Group, Loading)
factor125_feature_order = rev(factor125_loading$Feature)
factor125_feature_labels = setNames(factor125_loading$Compound, factor125_loading$Feature)
factor125_abundance = factor125_abundance %>%
  inner_join(select(factor125_loading, Feature, Group), by = "Feature") %>%
  mutate(
    Feature = factor(Feature, levels = factor125_feature_order),
    Sample = factor(Sample, levels = unique(Sample))
  )
abundance_limit = max(abs(factor125_abundance$Value), na.rm = TRUE)
p125_heatmap = ggplot(factor125_abundance, aes(Sample, Feature, fill = Value)) +
  geom_tile(colour = "#b7b7b7", linewidth = 0.15) +
  facet_grid(Group ~ ., scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = factor125_feature_labels, position = "right") +
  scale_fill_gradient2(low = "#212B50", mid = "white", high = "#FF506E",
                       midpoint = 0, limits = c(-abundance_limit, abundance_limit)) +
  labs(x = NULL, y = NULL, fill = "Scaled abundance") +
  theme_source("right", 7) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
save_source_pdf(p125_heatmap, "Supp_Figure_11b_2.pdf", 10, 8)

factor125_loading = factor125_loading %>%
  mutate(Feature = factor(Feature, levels = factor125_feature_order))
loading_limit = max(abs(factor125_loading$Loading), na.rm = TRUE)
p125_loading = ggplot(factor125_loading, aes(y = Feature)) +
  geom_segment(aes(x = 0, xend = Loading, yend = Feature, colour = Loading > 0), linewidth = 1.2) +
  geom_vline(xintercept = 0, colour = "#777777", linewidth = 0.25) +
  facet_grid(Group ~ ., scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = factor125_feature_labels) +
  scale_x_continuous(limits = c(-loading_limit, loading_limit)) +
  scale_colour_manual(values = c(`FALSE` = "#474e93", `TRUE` = "#FF506E"), guide = "none") +
  labs(x = "Factor loading", y = NULL) + theme_source("none", 7)
save_source_pdf(p125_loading, "Supp_Figure_11b_3.pdf", 7, 8)

signature = read_mofa("Signature_membership")
reference = read_mofa("Signature_reference")
signature_panels = list(
  Factor1 = c("metabolites", "lipids", "proteins"),
  Factor2 = c("metabolites", "lipids", "proteins"),
  Factor3 = "proteins", Factor5 = "proteins"
)
signature_venn = function(factor_name, view) {
  x = signature %>% filter(Factor == factor_name, View == view) %>% select(Set, Feature)
  r = reference %>% filter(View == view) %>% select(Set, Feature)
  joined = bind_rows(x, r)
  sets = split(joined$Feature, joined$Set)
  title = paste(sub("Factor", "Factor ", factor_name), ":",
                c(metabolites = "Metabolomics", lipids = "Lipidomics", proteins = "Proteomics")[[view]])
  grDevices::pdf(file = NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  patchwork::wrap_elements(full = grid::grid.grabExpr(
    print(plot(eulerr::euler(sets, shape = "circle"),
               quantities = list(type = "counts", cex = 0.7),
               labels = list(cex = 0.6), main = title))
  ))
}
signature_plots = unlist(lapply(names(signature_panels), function(factor_name) {
  lapply(signature_panels[[factor_name]], function(view) signature_venn(factor_name, view))
}), recursive = FALSE)
save_source_pdf(patchwork::wrap_plots(signature_plots, ncol = 3), "Supp_Figure_12b_1.pdf", 15, 10)

panel = read_mofa("Factor_panel") %>%
  mutate(Source = factor(Source, levels = c("Metabolomics", "Lipidomics", "Proteomics"))) %>%
  count(Factor, Source, name = "n")
p_panel = ggplot(panel, aes(Factor, n, fill = Source)) + geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = n), position = position_dodge(width = 0.75), vjust = -0.2, size = 3) +
  scale_fill_manual(values = palette_omics) + labs(y = "Number of features", x = NULL, title = "Number of features in each MOFA factor signature") +
  theme_source("right")
save_source_pdf(p_panel, "Supp_Figure_12a.pdf", 5, 4)
