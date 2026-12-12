# Figure 2: association of PMOS with incident aging-related diseases.
source("plotting/plot_utils.R")
res <- read_result("disease_associations", "results.rds")

# ---------------- Panel a: hazard ratios, Model 3 ----------------
hr <- res$associations[model == "M3" & endpoint %in% names(CATEGORY_LABELS)]
hr[, `:=`(outcome = CATEGORY_LABELS[endpoint], significant = p < 0.05,
          events_pmos = sprintf("%d / %d", pmos_events, pmos_n),
          events_non_pmos = sprintf("%d / %d", non_pmos_events, n - pmos_n),
          hr_text = paste(format_ci(HR, HR_lower, HR_upper), format_p(p), sep = "   "))]
p_a <- text_column(hr, "outcome", "events_pmos", "PMOS\nevents / n") +
  text_column(hr, "outcome", "events_non_pmos", "Non-PMOS\nevents / n") +
  forest_panel(hr, "outcome", "HR", "HR_lower", "HR_upper", "significant") +
  text_column(hr, "outcome", "hr_text", "HR (95% CI)   P") + plot_layout(widths = c(1, 1.2, 1.6, 2))

# ---------------- Panel b: standardized cumulative incidence ----------------
curves <- res$curves[group != "Difference"][, pmos := as.integer(group == "PMOS")]
difference <- res$curves[group == "Difference" & time == max(time)]
p_b <- curve_panel(curves, ylab = "Standardized cumulative incidence (%)") +
  annotate("text", x = 0.3, y = Inf, vjust = 1.2, hjust = 0, size = 2.3,
           label = sprintf("Difference at 10 years\n%.1f percentage points\n(95%% CI %.1f to %.1f)",
                           100 * difference$estimate, 100 * difference$lower, 100 * difference$upper))

figure <- wrap_elements(full = p_a) + p_b + plot_layout(widths = c(3, 1)) + plot_annotation(tag_levels = "a")
save_figure(figure, "Figure2", 183, 80)
