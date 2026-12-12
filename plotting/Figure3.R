# Figure 3: association of PMOS with the progression of aging-related diseases. Panel a (multistate diagram) was
# drawn manually.
source("plotting/plot_utils.R")
res <- read_result("multimorbidity", "results.rds")

# ---------------- Panel b: transition hazard ratios ----------------
tr <- copy(res$transitions)
tr[, `:=`(label = paste(as.roman(.I), transition), significant = p < 0.05,
          events_pmos = sprintf("%d / %d", pmos_events, pmos_at_risk),
          events_non_pmos = sprintf("%d / %d", events - pmos_events, at_risk - pmos_at_risk),
          hr_text = paste(format_ci(HR, HR_lower, HR_upper), format_p(p), sep = "   "))]
p_b <- wrap_elements(full = text_column(tr, "label", "events_pmos", "PMOS\nevents / n") +
  text_column(tr, "label", "events_non_pmos", "Non-PMOS\nevents / n") +
  forest_panel(tr, "label", "HR", "HR_lower", "HR_upper", "significant") +
  text_column(tr, "label", "hr_text", "HR (95% CI)   P") + plot_layout(widths = c(1, 1.2, 1.6, 2)))

# ---------------- Panels c-d: state occupation over 10 years and from age 50 to 80 ----------------
state_panels <- function(d, states, titles, x, xlab, difference_text) wrap_plots(lapply(seq_along(states), function(k) {
  z <- d[state == states[k]]
  diff_row <- z[is.na(pmos) & get(x) == max(get(x))]
  curve_panel(z, x = x, xlab = xlab, ylab = "State occupation probability (%)") + labs(title = titles[k]) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.2, size = 2.3, label = difference_text(diff_row, states[k]))
}), guides = "collect")
p_c <- state_panels(res$occupation, c("First_disease", "Multimorbidity", "Death"),
                    c("First disease", "Multimorbidity", "Death"), "time", "Years since baseline",
                    function(z, s) sprintf("Difference at 10 years\n%.1f percentage points\n(95%% CI %.1f to %.1f)",
                                           100 * z$estimate, 100 * z$lower, 100 * z$upper))
years <- res$years_lived
p_d <- state_panels(res$healthspan, c("Disease_free", "With_disease", "Multimorbidity"),
                    c("Disease-free", "With aging-related disease", "With multimorbidity"), "time", "Age (years)",
                    function(z, s) {
                      y <- years[variable == s]
                      sprintf("Difference %+.1f years\n(95%% CI %.1f to %.1f)", y$difference, y$difference_lower, y$difference_upper)
                    })

figure <- p_b / wrap_elements(full = p_c) / wrap_elements(full = p_d) + plot_annotation(tag_levels = list(c("b", "c", "d")))
save_figure(figure, "Figure3", 183, 170)
