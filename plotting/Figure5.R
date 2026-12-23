# Figure 5: PMOS, Life's Essential 8 and the risk of any aging-related disease.
source("plotting/plot_utils.R")
res <- read_result("effect_modification", "results.rds")
MODIFIER_LABELS <- c(le8_total = "Overall LE8 score", le8_diet = "DASH dietary pattern", le8_activity = "Physical activity",
                     le8_nicotine = "Nicotine exposure", le8_sleep = "Sleep health", bmi = "Body mass index",
                     lipids = "Non-HDL cholesterol", glucose = "Glycated hemoglobin", bp = "Blood pressure",
                     n_factors = "Adverse health factors", n_behaviors = "Unfavorable health behaviors")
GROUP_COLORS <- c(`Without PMOS` = COLORS[["non_pmos"]], `With PMOS` = COLORS[["pmos"]])
level_label <- function(level, n_levels) if (n_levels == 2) c("Favorable", "Unfavorable")[level] else c("0-1", "2", "≥3")[level]

# Joint groups: g = 2 * (level - 1) + PMOS
group_rows <- function(modifiers) rbind_list(lapply(modifiers, function(m) {
  hr <- res$joint[[m]]$groups
  risk <- res$risks[modifier == m & startsWith(quantity, "risk_group")]
  level <- as.integer(as.character(hr$joint)) %/% 2 + 1
  data.table(modifier = MODIFIER_LABELS[[m]], level = level_label(level, max(level)),
             group = ifelse(as.integer(as.character(hr$joint)) %% 2 == 1, "With PMOS", "Without PMOS"),
             HR = hr$HR, HR_lower = hr$HR_lower, HR_upper = hr$HR_upper,
             risk = 100 * risk$estimate, risk_lower = 100 * risk$lower, risk_upper = 100 * risk$upper)
}))
dumbbell <- function(d) ggplot(d, aes(risk, row)) +
  geom_line(aes(group = row), colour = "grey60", linewidth = 0.4) + geom_point(aes(colour = group), size = 1.8) +
  scale_colour_manual(values = GROUP_COLORS) + labs(x = "Standardized 10-year risk (%)", y = NULL, colour = NULL) + theme_figure()

# ---------------- Panel a: joint hazard ratios and standardized 10-year risks ----------------
joint <- group_rows(names(MODIFIER_LABELS)[1:9])
joint[, row := factor(paste(modifier, level), rev(unique(paste(modifier, level))))]
p_a <- ggplot(joint, aes(HR, row, xmin = HR_lower, xmax = HR_upper, colour = group)) +
  geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey60") +
  geom_errorbar(width = 0, orientation = "y", linewidth = 0.4, position = position_dodge(0.5)) + geom_point(size = 1.6, position = position_dodge(0.5)) +
  scale_colour_manual(values = GROUP_COLORS) + scale_x_log10() + labs(x = "Hazard ratio (95% CI)", y = NULL, colour = NULL) +
  theme_figure() | dumbbell(joint)

# ---------------- Panel b: numbers of adverse health factors and unfavorable health behaviors ----------------
counts <- group_rows(c("n_factors", "n_behaviors"))
counts[, row := factor(paste(modifier, level), rev(unique(paste(modifier, level))))]
p_b <- dumbbell(counts)

# ---------------- Panel c: women with PMOS, risk by level and attributable fraction ----------------
# Points and lines: estimates and 95% CIs; shaded areas: distribution of the estimates across bootstrap resamples
af <- res$attributable$risk[startsWith(quantity, "risk_level")]
af[, `:=`(panel = MODIFIER_LABELS[modifier], level = as.integer(sub("risk_level", "", quantity)))]
af[, n_levels := max(level), by = modifier]
densities <- res$attributable$boot[, {
  d <- density(100 * estimate, from = 100 * min(estimate), to = 100 * max(estimate))
  .(risk = d$x, width = 0.40 * d$y / max(d$y))
}, by = .(modifier, level)]
densities[, panel := MODIFIER_LABELS[modifier]]
fractions <- res$attributable$risk[quantity == "attributable_fraction"]
fractions[, `:=`(panel = MODIFIER_LABELS[modifier],
                 text = sprintf("Attributable fraction\n%.1f%% (%.1f to %.1f)", 100 * estimate, 100 * lower, 100 * upper))]
panel_c <- function(m) {
  d <- af[modifier == m]
  ggplot(d) +
    geom_ribbon(data = densities[modifier == m], aes(y = risk, xmin = level + 0.06, xmax = level + 0.06 + width, group = level,
                                                     fill = factor(level)), orientation = "y", alpha = 0.65, show.legend = FALSE) +
    geom_linerange(aes(x = level - 0.06, ymin = 100 * lower, ymax = 100 * upper), colour = COLORS[["pmos"]], linewidth = 0.4) +
    geom_point(aes(x = level - 0.06, y = 100 * estimate), colour = COLORS[["pmos"]], size = 1.4) +
    geom_text(data = fractions[modifier == m], aes(x = -Inf, y = Inf, label = text), hjust = -0.05, vjust = 1.2, size = 2.2) +
    facet_wrap(~panel) + scale_x_continuous(breaks = d$level, labels = level_label(d$level, d$n_levels[1]), limits = c(0.4, max(d$level) + 0.6)) +
    scale_fill_manual(values = if (nrow(d) == 2) c("#DDA0B4", COLORS[["pmos"]]) else c("#E3B1C1", "#D07F98", COLORS[["pmos"]])) +
    coord_cartesian(ylim = c(0, 47)) + labs(x = NULL, y = if (m == "le8_total") "10-year risk in women with PMOS (%)") + theme_figure()
}
p_c <- wrap_plots(lapply(unique(af$modifier), panel_c), nrow = 1)

figure <- wrap_elements(full = p_a) / (p_b | wrap_elements(full = p_c)) + plot_layout(heights = c(2, 1)) + plot_annotation(tag_levels = "a")
save_figure(figure, "Figure5", 183, 200)
