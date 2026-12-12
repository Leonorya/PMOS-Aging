# Figure 4: association of PMOS with biological aging. Panel b (clock workflow) and the anatomical drawing of panel c
# were drawn manually.
source("plotting/plot_utils.R")
res <- read_result("biological_aging", "results.rds")
cell_groups <- unique(fread(file.path(DATA_DIR, "cell_type_markers.csv"))[, .(clock = cell_type, cell_group)])
PHENOTYPE_LABELS <- c(fi49 = "Frailty index (FI49)", phenoage_acceleration = "PhenoAge acceleration",
                      kdm_acceleration = "KDM age acceleration", telomere_z = "Telomere length")

# ---------------- Panel a: whole-body aging phenotypes (SD units) ----------------
wb <- copy(res$whole_body)[, `:=`(label = PHENOTYPE_LABELS[phenotype], significant = p < 0.05,
                                  text = paste(format_ci(beta_sd, lower_sd, upper_sd), format_p(p), sep = "   "))]
p_a <- wrap_elements(full = forest_panel(wb, "label", "beta_sd", "lower_sd", "upper_sd", "significant", reference = 0,
                                         log_scale = FALSE, xlab = "β (95% CI)") +
  text_column(wb, "label", "text", "β (95% CI)   P") + plot_layout(widths = c(1, 1.2)))

# ---------------- Panel c: organ age gaps ----------------
organs <- res$clock_associations[kind == "organs"]
organs[, `:=`(label = clock, significance = fifelse(fdr < 0.05, "FDR < 0.05", fifelse(p < 0.05, "P < 0.05", "P ≥ 0.05")))]
organs <- organs[order(clock == "Organismal")]
organs[, label := factor(label, rev(label))]
p_c <- ggplot(organs, aes(estimate, label, xmin = lower, xmax = upper, colour = significance, shape = significance)) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey60") +
  geom_errorbar(width = 0, orientation = "y", linewidth = 0.4) + geom_point(size = 1.8, fill = "white") +
  scale_colour_manual(values = c(`FDR < 0.05` = COLORS[["pmos"]], `P < 0.05` = COLORS[["pmos"]], `P ≥ 0.05` = COLORS[["nonsig"]])) +
  scale_shape_manual(values = c(`FDR < 0.05` = 16, `P < 0.05` = 21, `P ≥ 0.05` = 16)) +
  labs(x = "β (years)", y = NULL, colour = NULL, shape = NULL) + theme_figure()

# ---------------- Panel d: cell-type age gaps, -log10 P by cell group ----------------
cells <- merge(res$clock_associations[kind == "cells"], cell_groups, by = "clock")
cells[, `:=`(significance = fifelse(fdr < 0.05, "FDR < 0.05", fifelse(p < 0.05, "P < 0.05", "P ≥ 0.05")),
             direction = fifelse(estimate > 0, "β > 0", "β < 0"))]
cells <- cells[order(cell_group, clock)][, position := .I]
fdr_line <- cells[fdr < 0.05, if (.N) min(-log10(p)) else NA_real_]
p_d <- ggplot(cells, aes(position, -log10(p), colour = significance, fill = significance, shape = direction)) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, linewidth = 0.3, colour = "grey60") +
  geom_hline(yintercept = fdr_line, linetype = 2, linewidth = 0.3, colour = COLORS[["pmos"]]) +
  geom_point(size = 1.8) +
  ggrepel::geom_text_repel(data = cells[p < 0.05], aes(label = clock), size = 2.2, colour = "black", seed = SEED) +
  scale_colour_manual(values = c(`FDR < 0.05` = COLORS[["pmos"]], `P < 0.05` = COLORS[["pmos"]], `P ≥ 0.05` = COLORS[["nonsig"]])) +
  scale_fill_manual(values = c(`FDR < 0.05` = COLORS[["pmos"]], `P < 0.05` = "white", `P ≥ 0.05` = COLORS[["nonsig"]])) +
  scale_shape_manual(values = c(`β > 0` = 24, `β < 0` = 25)) +
  scale_x_continuous(breaks = cells[, mean(position), by = cell_group]$V1, labels = cells[, mean(position), by = cell_group]$cell_group) +
  labs(x = NULL, y = expression(-log[10]~italic(P)), colour = NULL, fill = NULL, shape = NULL) + theme_figure()

figure <- (p_a | p_c) / p_d + plot_layout(heights = c(1.4, 1)) + plot_annotation(tag_levels = list(c("a", "c", "d")))
save_figure(figure, "Figure4", 183, 160)
