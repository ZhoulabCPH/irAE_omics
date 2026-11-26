source("./scripts/00_plot_helpers.R")
suppressPackageStartupMessages({
  library(ggrepel)
  library(ggnewscale)
  library(eulerr)
  library(pheatmap)
  library(igraph)
  library(gghalves)
  library(ggpubr)
  library(ggcorrplot2)
  library(ComplexHeatmap)
  library(clusterProfiler)
  library(enrichplot)
})

source_file = "SourceData_02_pathway_analysis.xlsx"
sheet = function(x) read_source_sheet(source_file, x)
tm_qea = sheet("TM_QEA")
lipid_qea = sheet("Lipid_QEA")
lipid_kegg = sheet("Lipid_KEGG_matrix")
lipid_subclass = sheet("Lipid_subclass_matrix")
pathway_acyl = sheet("Pathway_acyl")
hallmark_gsea = sheet("Hallmark_GSEA")
immprot_gsea = sheet("ImmProt_GSEA")
gsea_rank = sheet("GSEA_rank")
gsea_genesets = sheet("GSEA_genesets")
hit_matrix = sheet("ImmProt_hit_matrix")
venn_membership = sheet("Venn_membership")
hallmark_nodes = sheet("Hallmark_PC_nodes")
hallmark_edges = sheet("Hallmark_PC_edges")
hallmark_heatmap = sheet("Hallmark_heatmap")
hallmark_membership = sheet("Hallmark_membership")
immprot_heatmap = sheet("ImmProt_heatmap")
protein_metabolism = sheet("Protein_metabolism")
metabolic_nodes = sheet("Metabolic_PC_nodes")
metabolic_edges = sheet("Metabolic_PC_edges")
metabolic_heatmap = sheet("Metabolic_PC_heatmap")
inflammation = sheet("Inflammation")

metabolic_mat = metabolic_heatmap %>%
  select(Feature, Sample, Value) %>%
  pivot_wider(names_from = Sample, values_from = Value) %>%
  tibble::column_to_rownames("Feature") %>%
  as.matrix()
stopifnot(identical(dim(metabolic_mat), c(12L, 47L)))
metabolic_omics = data.frame(
  Layer = factor(c(rep("Metabolites", 7), rep("Proteins", 5)),
                 levels = c("Metabolites", "Proteins")),
  row.names = rownames(metabolic_mat)
)
metabolic_groups = data.frame(
  Group = factor(sub("-.*", "", colnames(metabolic_mat)),
                 levels = c("C", "M", "S"), labels = c("Control", "Mild", "Severe")),
  row.names = colnames(metabolic_mat)
)
pheatmap::pheatmap(
  metabolic_mat, cluster_rows = FALSE, cluster_cols = FALSE,
  gaps_row = 7, gaps_col = c(11, 25), border_color = "#B8BBC0",
  color = grDevices::colorRampPalette(c("#474E93", "white", "#FA812F"))(100),
  breaks = seq(-4, 4, length.out = 101),
  annotation_row = metabolic_omics, annotation_col = metabolic_groups,
  annotation_colors = list(
    Layer = c(Metabolites = "#B9CEDC", Proteins = "#E9B98B"),
    Group = c(Control = "#A887B2", Mild = "#C6CEFB", Severe = "#E45035")
  ),
  fontsize_row = 9, fontsize_col = 5, angle_col = 90,
  filename = file.path(reproduced_figure_root, "Supp_Figure_6b.pdf"),
  width = 10.5, height = 4.6
)

qea_clinical_plot = function(x, color) {
  x = x %>%
    mutate(
      Group = factor(Group, levels = c("irAE_Severe", "Age", "BMI", "Sex_Female", "Stage_IV", "Lung_with")),
      name = factor(name, levels = unique(name))
    )
  annotation = distinct(x, name, class) %>% mutate(Group2 = "Annot")
  ggplot() +
    geom_tile(data = annotation, aes(Group2, name, fill = class), width = 0.25) +
    new_scale_fill() +
    geom_point(data = x, aes(Group, name, shape = qea_fdr < 0.05, size = -log10(qea_fdr), fill = -log10(qea_fdr))) +
    scale_shape_manual(values = c(21, 22)) +
    scale_fill_gradient(low = "white", high = color) +
    theme_source("right")
}

save_source_pdf(
  qea_clinical_plot(tm_qea, "#ff0f98") /
    qea_clinical_plot(lipid_qea, "#1c6bff") + plot_layout(heights = c(3.8, 1)),
  "Supp_Figure_3ab.pdf", 9, 14
)

qea_volcano = function(x) {
  x = x %>%
    filter(Group == "irAE_Severe") %>%
    mutate(sig = qea_fdr < 0.05 & impact > 0.1, label = ifelse(sig, name, ""))
  ggplot(x, aes(impact, -log10(qea_fdr), size = hits_in_topology, fill = sig, label = label)) +
    geom_hline(yintercept = -log10(0.05), linetype = "dotted") +
    geom_vline(xintercept = 0.1, linetype = "dotted") +
    geom_point(shape = 21, colour = "black", alpha = 0.8) +
    geom_text_repel(size = 2) +
    scale_fill_manual(values = c(`FALSE` = "#c1c1c1", `TRUE` = "#afc7e6")) +
    labs(x = "Pathway impact", y = "-log10(FDR P)") +
    theme_source("top")
}
save_source_pdf(qea_volcano(tm_qea) + qea_volcano(lipid_qea), "Figure_3ac.pdf", 10, 5.5)

qea_score_plot = function(x) {
  z = x %>%
    filter(Group == "irAE_Severe", qea_fdr < 0.05, impact > 0.1, DA_Up + DA_Down > 0) %>%
    mutate(score = (DA_Up - DA_Down) / hits_in_topology) %>%
    arrange(score) %>%
    mutate(name = factor(name, levels = unique(name)))
  p_count = z %>%
    select(name, DA_Up, DA_Down) %>%
    pivot_longer(c(DA_Up, DA_Down), names_to = "Direction", values_to = "Count") %>%
    mutate(Count = ifelse(Direction == "DA_Down", -Count, Count)) %>%
    ggplot(aes(Count, name, fill = Direction)) +
    geom_col(width = 0.6) +
    geom_vline(xintercept = 0) +
    scale_x_continuous(labels = abs) +
    theme_source("top")
  p_score = ggplot(z) +
    geom_segment(aes(x = 0, xend = score, y = name, yend = name)) +
    geom_point(aes(score, name, size = hits_in_topology), shape = 22, fill = "#da3b46", colour = "white") +
    labs(x = "Differential abundance score", y = NULL) +
    theme_source("top")
  p_count + p_score
}
save_source_pdf(
  qea_score_plot(tm_qea) / qea_score_plot(lipid_qea) + plot_layout(heights = c(3, 1)),
  "Figure_3bd.pdf", 10, 11
)

matrix_dot = function(x, y_col, count_col) {
  y_levels = unique(x[[y_col]][order(x$y)])
  x_levels = unique(x$Pathway[order(x$x)])
  ggplot() +
    geom_point(data = x[x[[count_col]] == 0, ], aes(x, y, colour = Direction), shape = 4, size = 2.8) +
    geom_point(data = x[x[[count_col]] > 0, ], aes(x, y, size = .data[[count_col]], colour = Direction)) +
    scale_colour_manual(values = c(Down = "#3b82f6", Up = "#ef4444")) +
    scale_x_continuous(breaks = seq_along(x_levels), labels = x_levels) +
    scale_y_continuous(breaks = seq_along(y_levels), labels = y_levels) +
    coord_flip() +
    theme_source("right")
}
save_source_pdf(
  matrix_dot(lipid_kegg, "Var1", "Freq") / matrix_dot(lipid_subclass, "Class.II", "Count"),
  "Supp_Figure_3cd.pdf", 14, 8
)

acyl_plot = function(pathway_name) {
  x = filter(pathway_acyl, Pathway == pathway_name)
  fc_limit = max(abs(pathway_acyl$log_FC), na.rm = TRUE)
  ggplot(x) +
    geom_point(aes(CN, DB), colour = "black", size = 1, alpha = 0.4) +
    geom_point(aes(CN, DB, size = -log10(all_p_adj), fill = log_FC), shape = 21, colour = "black") +
    scale_fill_gradient2(low = "#1c6bff", mid = "white", high = "#ff0f98", midpoint = 0, limits = c(-fc_limit, fc_limit), oob = scales::squish) +
    facet_wrap(~Class.II, scales = "free", ncol = 4) +
    theme_source("right")
}
save_source_pdf(
  acyl_plot("Glycerophospholipid metabolism") / acyl_plot("Ether lipid metabolism") + plot_layout(heights = c(3, 2)),
  "Figure_3e.pdf", 11, 12.5
)

make_gsea_object = function(analysis) {
  ranks = filter(gsea_rank, Analysis == analysis)
  gene_list = setNames(ranks$Rank_score, ranks$Gene)
  sets = filter(gsea_genesets, Analysis == analysis)
  # Reconstruct the plotting object from the authoritative saved results.
  # Plotting must not rerun stochastic NES/P-value estimation.
  results = switch(analysis, Hallmark = hallmark_gsea, ImmProt = immprot_gsea)
  stopifnot(!is.null(results), !anyDuplicated(names(gene_list)))
  term_genes = distinct(sets, set_id, gene_symbol)
  methods::new("gseaResult", result = as.data.frame(results),
    geneList = sort(gene_list, decreasing = TRUE),
    geneSets = split(term_genes$gene_symbol, term_genes$set_id),
    params = list(exponent = 1), organism = "Homo sapiens",
    setType = analysis, keytype = "SYMBOL", readable = FALSE)
}

hallmark_selected = hallmark_gsea %>% filter(p.adjust < 0.05)
stopifnot(nrow(hallmark_selected) == 6L)
hallmark_object = make_gsea_object("Hallmark")
hallmark_object@result$Description = gsub(
  "_", " ", sub("^HALLMARK_", "", hallmark_object@result$Description)
)
hallmark_curves = lapply(seq_len(nrow(hallmark_selected)), function(i) {
  row = hallmark_selected[i, ]
  label = gsub("_", " ", sub("^HALLMARK_", "", row$Description))
  patchwork::wrap_elements(full = grid::grid.grabExpr(
    print(enrichplot::gseaplot2(
      hallmark_object, geneSetID = row$ID,
      title = paste0(stringr::str_wrap(label, width = 26),
                     "\nNES = ", round(row$NES, 2),
                     "  |  FDR P = ", signif(row$p.adjust, 2)),
      base_size = 7, pvalue_table = FALSE
    ))
  ))
})
save_source_pdf(patchwork::wrap_plots(hallmark_curves, ncol = 3),
                "Supp_Figure_4a.pdf", 15.5, 9)

gsea_bar = function(x) {
  z = x %>% filter(p.adjust < 0.05) %>% arrange(NES)
  ggplot(z, aes(NES, factor(Description, levels = Description), fill = NES > 0)) +
    geom_col(colour = "black", width = 0.7) +
    scale_fill_manual(values = c(`TRUE` = "#fa812f", `FALSE` = "#474e93")) +
    labs(y = NULL) + theme_source("top")
}
save_source_pdf(gsea_bar(hallmark_gsea), "Figure_4b.pdf", 8, 4.5)

hit_mat = hit_matrix %>%
  pivot_wider(names_from = Gene, values_from = Hit, values_fill = 0) %>%
  tibble::column_to_rownames("Pathway") %>% as.matrix()
hit_heatmap = ComplexHeatmap::Heatmap(
  hit_mat, name = "Hit", col = c(`0` = "white", `1` = "#da4848"),
  cluster_rows = TRUE, cluster_columns = TRUE,
  show_row_names = FALSE, show_column_names = FALSE,
  show_heatmap_legend = TRUE
)
hit_heatmap_grob = grid::grid.grabExpr({
  hit_heatmap_drawn <<- ComplexHeatmap::draw(hit_heatmap)
})
hit_row_order = rownames(hit_mat)[ComplexHeatmap::row_order(hit_heatmap_drawn)]
hit_bars = immprot_gsea %>%
  filter(p.adjust < 0.05, Description %in% hit_row_order) %>%
  mutate(Description = factor(Description, levels = rev(hit_row_order))) %>%
  ggplot(aes(NES, Description, fill = NES > 0)) +
  geom_col(colour = "black", width = 0.7) +
  scale_fill_manual(values = c(`TRUE` = "#fa812f", `FALSE` = "#474e93"), guide = "none") +
  labs(y = NULL) + theme_source("none")
save_source_pdf(
  hit_bars + patchwork::wrap_elements(full = hit_heatmap_grob) + plot_layout(widths = c(1, 1.5)),
  "Supp_Figure_5a.pdf", 20, 10
)

plot_venn_pages = function(panel, file_name, groups = NULL, label_cex = 1) {
  x = filter(venn_membership, Panel == panel)
  sets = split(x$Feature, x$Set)
  pdf(file.path(reproduced_figure_root, file_name), width = 4, height = 4)
  if (is.null(groups)) groups = list(names(sets))
  for (g in groups) print(plot(
    euler(sets[g], shape = "circle"),
    quantities = list(type = "counts", cex = label_cex),
    labels = list(cex = label_cex), edges = list(col = "black", lex = 2)
  ))
  dev.off()
}
plot_venn_pages("Hallmark", "Supp_Figure_4c.pdf", label_cex = 0.65)
plot_venn_pages("ImmProt", "Supp_Figure_5b.pdf", split(names(split(filter(venn_membership, Panel == "ImmProt")$Feature, filter(venn_membership, Panel == "ImmProt")$Set)), ceiling(seq_along(unique(filter(venn_membership, Panel == "ImmProt")$Set)) / 3)))

make_graph = function(nodes, edges) {
  g = graph_from_data_frame(edges[, c("X1", "X2")], directed = FALSE, vertices = nodes)
  V(g)$color = nodes$Color[match(V(g)$name, nodes$Node)]
  V(g)$shape = nodes$Shape[match(V(g)$name, nodes$Node)]
  V(g)$size = nodes$Size[match(V(g)$name, nodes$Node)]
  E(g)$color = edges$Color
  E(g)$width = edges$Width
  g
}
pdf(file.path(reproduced_figure_root, "Supp_Figure_4d.pdf"), width = 6, height = 6)
g = make_graph(hallmark_nodes, hallmark_edges)
set.seed(3); plot(cluster_walktrap(g), g, vertex.size = 8, vertex.label.cex = 0.7)
set.seed(7); plot(g, vertex.size = 8, vertex.label.cex = 0.65, vertex.frame.color = "white")
dev.off()

wide_matrix = function(x) x %>% pivot_wider(names_from = Sample, values_from = Value) %>% tibble::column_to_rownames("Feature") %>% as.matrix()
hallmark_mat = wide_matrix(hallmark_heatmap)
pheatmap::pheatmap(
  hallmark_mat, cluster_rows = TRUE, cluster_cols = FALSE,
  color = colorRampPalette(c("#474e93", "white", "#fa812f"))(100),
  filename = file.path(reproduced_figure_root, "Supp_Figure_4b.pdf"), width = 7.5, height = 6
)

immprot_mat = wide_matrix(immprot_heatmap)
immprot_colours = c(
  colorRampPalette(c("#474e93", "white"))(max(1, round(abs(min(immprot_mat)) * 50))),
  colorRampPalette(c("white", "#fa812f"))(max(1, round(max(immprot_mat) * 50)))
)
pheatmap::pheatmap(
  immprot_mat, clustering_distance_rows = "euclidean", clustering_method = "average",
  cluster_rows = TRUE, cluster_cols = FALSE, color = immprot_colours,
  filename = file.path(reproduced_figure_root, "Supp_Figure_5c.pdf"), width = 8, height = 6
)

pathway_plot = protein_metabolism %>% filter(FDR < 0.05) %>% arrange(desc(FDR))
p1 = ggplot(pathway_plot, aes(-log10(FDR) + log10(0.05), factor(Description, levels = Description), fill = -log10(FDR))) + geom_col(colour = "black") + scale_fill_gradient(low = "white", high = "#2f4858") + theme_source("right")
p2 = ggplot(pathway_plot, aes(1, factor(Description, levels = Description), size = FoldEnrichment, fill = -log10(FDR))) + geom_point(shape = 21) + scale_fill_gradient(low = "white", high = "#2f4858") + theme_source("right")
save_source_pdf(p1 + p2, "Figure_4c.pdf", 14, 6)

pdf(file.path(reproduced_figure_root, "Figure_4e.pdf"), width = 6, height = 6)
g = make_graph(metabolic_nodes, metabolic_edges)
set.seed(7)
plot(g, layout = igraph::layout_with_fr(g), vertex.size = V(g)$size,
     vertex.label.cex = 0.65, vertex.frame.color = "white",
     vertex.label.color = "black", main = "Metabolic Network with Weighted Edges")
dev.off()

inflammation_wide = inflammation %>% select(Id, Marker, Value) %>% pivot_wider(names_from = Marker, values_from = Value)
corr = cor(inflammation_wide[, setdiff(names(inflammation_wide), "Id")], use = "pairwise.complete.obs")
inflammation = inflammation %>% mutate(irAEs_stats = factor(irAEs_stats, levels = c("No severe irAE", "Severe irAE")))
p_marker = ggplot(inflammation, aes(irAEs_stats, Value, colour = irAEs_stats)) +
  geom_half_boxplot(outlier.shape = NA) + geom_jitter(aes(shape = Liver == "High"), width = 0.12, size = 2) +
  stat_compare_means(method = "wilcox.test", label = "p.format", size = 3) +
  scale_colour_manual(values = c("No severe irAE" = "#474e93", "Severe irAE" = "#fa812f")) +
  facet_wrap(~Marker, scales = "free", ncol = 5) + theme_source("none")
pdf(file.path(reproduced_figure_root, "Figure_4fg.pdf"), width = 8, height = 5)
p_cor_ellipse = ggcorrplot2::ggcorrplot(corr, method = "ellipse") +
  scale_fill_gradient2(low = "#7e7e7e", mid = "white", high = "#f98232", midpoint = 0, limits = c(-1, 1))
p_cor_number = ggcorrplot2::ggcorrplot(corr, method = "number") +
  scale_colour_gradient2(low = "#7e7e7e", mid = "white", high = "#f98232", midpoint = 0, limits = c(-1, 1))
print(p_cor_ellipse + p_cor_number)
print(p_marker)
dev.off()
