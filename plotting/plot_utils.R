# Palette, theme and shared panels sourced by every plotting script.
source("analysis/utils.R")
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})

FIGURE_DIR <- "figures"
COLORS <- c(pmos = "#B83A62", non_pmos = "#3E5C76", nonsig = "#8FA1B0", band = "#F3F5F6")
CATEGORY_LABELS <- c(any = "Any aging-related disease", CVD = "Cardiovascular disease", T2D = "Type 2 diabetes",
                     Cancer = "Cancer", Neuro = "Neurodegenerative disease", CKD = "Chronic kidney disease",
                     Liver = "Liver disease", COPD = "COPD")

theme_figure <- function(base_size = 7) theme_classic(base_size = base_size, base_family = "Arial") +
  theme(axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0),
        legend.key.size = unit(3, "mm"), plot.title = element_text(face = "bold", size = base_size))

format_ci <- function(est, lower, upper, digits = 2)
  sprintf(paste0("%.", digits, "f (%.", digits, "f to %.", digits, "f)"), est, lower, upper)
format_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

# Forest plot: one row per label; red markers for significant estimates; log scale for hazard ratios
forest_panel <- function(d, label, estimate, lower, upper, significant, reference = 1, log_scale = TRUE,
                         xlab = "HR (95% CI)") {
  d$label <- factor(d[[label]], rev(unique(d[[label]])))
  p <- ggplot(d, aes(x = .data[[estimate]], y = label, xmin = .data[[lower]], xmax = .data[[upper]],
                     colour = .data[[significant]])) +
    geom_vline(xintercept = reference, linetype = 2, linewidth = 0.3, colour = "grey60") +
    geom_errorbar(width = 0, orientation = "y", linewidth = 0.4) + geom_point(size = 1.6) +
    scale_colour_manual(values = c(`TRUE` = COLORS[["pmos"]], `FALSE` = COLORS[["nonsig"]]), guide = "none") +
    labs(x = xlab, y = NULL) + theme_figure()
  if (log_scale) p + scale_x_log10() else p
}
# Estimate and 95% CI text column beside a forest plot
text_column <- function(d, label, text, title) {
  d$label <- factor(d[[label]], rev(unique(d[[label]])))
  ggplot(d, aes(x = 0, y = label, label = .data[[text]])) + geom_text(size = 2.3, hjust = 0) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + labs(title = title, x = NULL, y = NULL) + theme_void(base_size = 7)
}

# Curves for women with PMOS and with PMOS set to absent, with 95% CI bands
curve_panel <- function(d, x = "time", xlab = "Years since baseline", ylab = "Probability (%)") {
  d <- d[!is.na(pmos)]
  d[, group := factor(ifelse(pmos == 1, "PMOS", "Non-PMOS"), c("PMOS", "Non-PMOS"))]
  ggplot(d, aes(x = .data[[x]], y = 100 * estimate, colour = group, fill = group, linetype = group)) +
    geom_ribbon(aes(ymin = 100 * lower, ymax = 100 * upper), colour = NA, alpha = 0.2) + geom_line(linewidth = 0.5) +
    scale_colour_manual(values = c(PMOS = COLORS[["pmos"]], `Non-PMOS` = COLORS[["non_pmos"]])) +
    scale_fill_manual(values = c(PMOS = COLORS[["pmos"]], `Non-PMOS` = COLORS[["non_pmos"]])) +
    scale_linetype_manual(values = c(PMOS = 1, `Non-PMOS` = 2)) +
    labs(x = xlab, y = ylab, colour = NULL, fill = NULL, linetype = NULL) + theme_figure()
}

save_figure <- function(plot, name, width_mm, height_mm) {
  dir.create(FIGURE_DIR, showWarnings = FALSE)
  ggsave(file.path(FIGURE_DIR, paste0(name, ".pdf")), plot, width = width_mm, height = height_mm, units = "mm",
         device = cairo_pdf)
}
