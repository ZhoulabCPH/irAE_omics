source("./scripts/00_plot_helpers.R")

x <- read_source_sheet("SourceData_signature_correlations.xlsx",
                       "Signature_correlation")
x <- x %>% group_by(View, Factor) %>% filter(n() >= 3L) %>% ungroup()
view_levels <- c("proteins", "lipids", "metabolites")
factor_levels <- c("Factor1", "Factor2", "Factor3", "Factor5")
panel_levels <- as.vector(t(outer(view_levels, factor_levels, paste, sep = " | ")))
x$Panel <- factor(paste(x$View, x$Factor, sep = " | "), levels = panel_levels)
x$Top25p <- as.logical(x$Top25p)
stopifnot(nrow(x) > 300L, !anyNA(x$Rank_correlation),
          all(x$Panel %in% panel_levels))

summary <- dplyr::bind_rows(lapply(split(x, x$Panel), function(group) {
  top <- group[group$Top25p, ]
  if (nrow(group) < 3L || nrow(top) < 3L) return(NULL)
  test <- cor.test(top$Rank_correlation, top$Loading, method = "pearson")
  data.frame(
    Panel = group$Panel[1],
    label = sprintf("r = %.3f, p = %s\n%d/%d in top 25%%",
                    unname(test$estimate),
                    format.pval(test$p.value, digits = 2, eps = 2.2e-16),
                    nrow(top), nrow(group))
  )
}))
summary$Panel <- factor(summary$Panel, levels = panel_levels)
fitted <- x %>%
  group_by(Panel) %>%
  filter(sum(Top25p) >= 3L, Top25p) %>%
  ungroup()
thresholds <- x %>%
  distinct(Panel, Threshold75, Threshold90) %>%
  tidyr::pivot_longer(c(Threshold75, Threshold90),
                      names_to = "Quantile", values_to = "Threshold")
thresholds <- dplyr::bind_rows(
  thresholds %>% mutate(y = Threshold),
  thresholds %>% mutate(y = -Threshold)
)

p <- ggplot(x, aes(Rank_correlation, Loading)) +
  geom_hline(data = thresholds, aes(yintercept = y, linetype = Quantile),
             colour = "#737A98", linewidth = 0.3, inherit.aes = FALSE) +
  geom_smooth(data = fitted, method = "lm", formula = y ~ x,
              colour = "#343457", fill = "#CDD1DA", linewidth = 0.45,
              se = TRUE) +
  geom_point(aes(colour = Top25p), size = 1.15, alpha = 0.85) +
  geom_text(data = summary, aes(label = label), x = -Inf, y = Inf,
            hjust = -0.04, vjust = 1.12, size = 2.45,
            inherit.aes = FALSE) +
  facet_wrap(~Panel, ncol = 4, scales = "free", drop = FALSE,
             labeller = as_labeller(function(z) {
               z <- gsub("proteins", "Proteomics", z)
               z <- gsub("lipids", "Lipidomics", z)
               z <- gsub("metabolites", "Metabolomics", z)
               gsub("Factor", "Factor ", z)
             })) +
  scale_colour_manual(values = c(`FALSE` = "#B1B6BC", `TRUE` = "#E34857"),
                      labels = c("Other selected features", "Top 25% |loading|"),
                      name = NULL) +
  scale_linetype_manual(values = c(Threshold75 = "dashed", Threshold90 = "dotted"),
                        labels = c("75th percentile", "90th percentile"),
                        name = "|Loading| threshold") +
  labs(x = "Correlation of within-sample abundance ranks with MOFA factor score",
       y = "MOFA feature loading") +
  theme_source("bottom", 8) +
  theme(strip.text = element_text(size = 7.5, face = "bold"),
        legend.box = "horizontal",
        plot.margin = margin(6, 8, 6, 8))

save_source_pdf(p, "Supp_Figure_12b_2.pdf", 14.2, 10.2)
