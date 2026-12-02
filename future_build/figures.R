library(ggplot2)
library(scales)
library(patchwork)
library(dplyr)

fig2_shapes <- c(
  "MNLFA linear" = 16,
  "MNLFA quadratic" = 15,
  "SEM Tree" = 17
)

fig2_linetypes <- c(
  "MNLFA linear" = "solid",
  "MNLFA quadratic" = "dashed",
  "SEM Tree" = "dotted"
)

fig3_dat_recreated <- perf_cell_all %>%
  filter(
    moderator %in% c("linear", "quadratic", "sigmoid"),
    estimand == "Power",
    true_noninvariance == TRUE,
    (
      popmodel == "1.1" &
        level == "Metric" &
        delta_nu == 0.5
    ) |
      (
        popmodel == "1.11" &
          level == "Scalar" &
          delta_lambda == 0.2
      )
  ) %>%
  mutate(
    method = factor(
      method,
      levels = c("MNLFA", "MNLFAQ", "SEMTREE"),
      labels = c(
        "MNLFA linear",
        "MNLFA quadratic",
        "SEM Tree"
      )
    ),
    moderator = factor(
      moderator,
      levels = c("linear", "quadratic", "sigmoid"),
      labels = c("Linear", "Quadratic", "Sigmoid")
    ),
    effect = case_when(
      level == "Metric" ~ paste0("Δλ = ", delta_lambda),
      level == "Scalar" ~ paste0("Δν = ", delta_nu)
    )
  ) %>%
  select(
    method, popmodel, N, moderator,
    delta_lambda, delta_nu, level,
    true_noninvariance, estimand,
    n_total, n_eval, n_reject,
    rate, mcse, mc_lower, mc_upper,
    missing_rate, effect
  )

fig2_dat <- fig3_dat_recreated

saveRDS(fig2_dat, "results/fig2_dat.rds")


plot_fig2_clean <- function(data, effect_levels, title) {
  
  data <- data %>%
    mutate(
      effect = factor(effect, levels = effect_levels)
    )
  
  ggplot(
    data,
    aes(
      x = N,
      y = rate,
      group = method,
      shape = method,
      linetype = method
    )
  ) +
    geom_line(
      linewidth = 0.55,
      colour = "#343231"
    ) +
    geom_point(
      size = 2.2,
      colour = "#343231"
    ) +
    scale_shape_manual(values = fig2_shapes) +
    scale_linetype_manual(values = fig2_linetypes) +
    scale_x_continuous(
      breaks = sort(unique(data$N))
    ) +
    scale_y_continuous(
      labels = percent_format(accuracy = 1),
      breaks = c(0, 0.5, 1),
      limits = c(0, 1)
    ) +
    facet_grid(
      effect ~ moderator,
      switch = "y"
    ) +
    labs(
      title = title,
      x = "Sample size",
      y = "Power",
      shape = NULL,
      linetype = NULL
    ) +
    theme_pub() +
    theme(
      panel.grid = element_blank(),
      
      axis.line = element_line(
        linewidth = 0.3,
        colour = "#343231"
      ),
      
      axis.text = element_text(
        size = 9,
        colour = "#343231"
      ),
      
      strip.background = element_blank(),
      
      strip.placement = "outside",
      
      strip.text.y.left = element_text(
        angle = 0,
        face = "plain",
        size = 10
      ),
      
      strip.text.x = element_text(
        face = "plain",
        size = 10
      ),
      
      panel.spacing.x = unit(1.2, "lines"),
      panel.spacing.y = unit(1.8, "lines"),
      
      panel.border = element_rect(
        colour = "#D0D0D0",
        fill = NA,
        linewidth = 0.3
      ),
      
      legend.position = "bottom",
      legend.background = element_blank(),
      
      plot.title = element_text(
        face = "bold",
        size = 12
      ),
      
      plot.margin = margin(15, 20, 15, 20)
    )
}

fig2a <- plot_fig2_clean(
  fig2_dat %>%
    filter(popmodel == "1.1", level == "Metric"),
  metric_effects,
  "A. Metric noninvariance"
)

fig2b <- plot_fig2_clean(
  fig2_dat %>%
    filter(popmodel == "1.11", level == "Scalar"),
  scalar_effects,
  "B. Scalar noninvariance"
)

fig2a
fig2b

fig2_combined <- (
  fig2a /
    fig2b
) +
  plot_layout(
    ncol = 1,
    heights = c(1, 1),
    guides = "collect"
  ) &
  theme(
    legend.position = "bottom",
    legend.justification = "center",
    legend.background = element_blank()
  )

fig2_combined

ggsave(
  "results/figure2a.pdf",
  fig2a,
  width = 10,
  height = 7.5
)

ggsave(
  "results/figure2b.pdf",
  fig2b,
  width = 10,
  height = 7.5
)

ggsave(
  filename = "results/figure2.pdf",
  plot = fig2_combined,
  width = 11.69,
  height = 8.27,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

saveRDS(
  fig2_combined,
  "results/figure2.rds"
)

#*Figure 2.* Statistical power of linear MNLFA, quadratic MNLFA, and SEM trees as a function of sample size, 
#moderator functional form, and effect magnitude. Panel A presents power to detect metric noninvariance in 
#population model 1.1 for loading effect magnitudes \(\Delta_\lambda = 0.1, 0.2, 0.3\), holding \(\Delta_\nu = 0.5\). 
#Panel B presents power to detect scalar noninvariance in population model 1.11 for intercept effect 
#magnitudes \(\Delta_\nu = 0.25, 0.5, 1.0\), holding \(\Delta_\lambda = 0.2\). 
#The smallest loading and intercept effect magnitudes were examined in exploratory simulation conditions. 
#Full condition-specific results are provided in Supplementary Table S2.


perf_sequential_all <- bind_rows(
  perf_sequential_cell,
  perf_sequential_cell_exploratory
)

ink <- "#343231"

fig4_theme <- theme_pub() +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(linewidth = 0.3, colour = ink),
    axis.text = element_text(size = 9, colour = ink),
    strip.background = element_blank(),
    strip.text = element_text(size = 10, face = "plain"),
    legend.position = "bottom",
    legend.background = element_blank(),
    plot.title = element_text(size = 11, face = "bold"),
    plot.margin = margin(8, 12, 8, 12)
  )

fig4_dat <- perf_sequential_all %>%
  filter(
    N == 1000,
    moderator %in% c("linear", "quadratic", "sigmoid"),
    (
      popmodel == "0" &
        delta_lambda == 0.2 &
        delta_nu == 0.5
    ) |
      (
        popmodel == "1.1" &
          delta_nu == 0.5
      ) |
      (
        popmodel == "1.11" &
          delta_lambda == 0.2
      )
  ) %>%
  mutate(
    method = factor(
      method,
      levels = c("MNLFA", "MNLFAQ", "SEMTREE"),
      labels = c("MNLFA linear", "MNLFA quadratic", "SEM Tree")
    ),
    moderator = factor(
      moderator,
      levels = c("linear", "quadratic", "sigmoid"),
      labels = c("Linear", "Quadratic", "Sigmoid")
    ),
    effect = case_when(
      popmodel == "0" ~ 0,
      popmodel == "1.1" ~ delta_lambda,
      popmodel == "1.11" ~ delta_nu
    )
  )

# ------------------------------------------------------------

ink <- "#343231"

method_shapes <- c(
  "MNLFA linear" = 16,
  "MNLFA quadratic" = 15,
  "SEM Tree" = 17
)

method_lines <- c(
  "MNLFA linear" = "solid",
  "MNLFA quadratic" = "dashed",
  "SEM Tree" = "dotted"
)

# Probability of reaching scalar testing
reach_summary <- fig4_dat %>%
  filter(popmodel %in% c("1.1", "1.11")) %>%
  mutate(
    condition = factor(
      popmodel,
      levels = c("1.1", "1.11"),
      labels = c("Metric-only MNI", "Scalar-only MNI")
    ),
    effect_value = if_else(
      popmodel == "1.1",
      delta_lambda,
      delta_nu
    )
  ) %>%
  group_by(
    condition, moderator, method, effect_value
  ) %>%
  summarise(
    n_total = n(),
    n_eval = sum(!is.na(metric_reject)),
    n_reached = sum(metric_reject == FALSE, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    rate = if_else(
      n_eval > 0,
      n_reached / n_eval,
      NA_real_
    ),
    mcse = sqrt(rate * (1 - rate) / n_eval),
    lower = pmax(0, rate - 1.96 * mcse),
    upper = pmin(1, rate + 1.96 * mcse)
  )

plot_reach <- function(data, title, x_label, breaks) {
  ggplot(
    data,
    aes(
      x = effect_value,
      y = rate,
      shape = method,
      linetype = method,
      group = method
    )
  ) +
    geom_line(
      colour = ink,
      linewidth = 0.6
    ) +
    geom_errorbar(
      aes(ymin = lower, ymax = upper),
      width = 0.012,
      colour = ink,
      linewidth = 0.3
    ) +
    geom_point(
      colour = ink,
      size = 2.4
    ) +
    scale_shape_manual(values = method_shapes) +
    scale_linetype_manual(values = method_lines) +
    scale_x_continuous(breaks = breaks) +
    scale_y_continuous(
      labels = percent_format(),
      breaks = c(0, 0.25, 0.5, 0.75, 1),
      limits = c(0, 1)
    ) +
    facet_wrap(~ moderator, nrow = 1) +
    labs(
      title = title,
      x = x_label,
      y = "Replications reaching scalar testing",
      shape = NULL,
      linetype = NULL
    ) +
    theme_pub() +
    theme(
      panel.grid = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "plain"),
      legend.position = "bottom"
    )
}

fig4b <- plot_reach(
  reach_summary %>%
    filter(condition == "Metric-only MNI"),
  "B. Metric-only noninvariance",
  expression(delta[lambda]),
  c(0.10, 0.20, 0.30)
)

fig4c <- plot_reach(
  reach_summary %>%
    filter(condition == "Scalar-only MNI"),
  "C. Scalar-only noninvariance",
  expression(delta[nu]),
  c(0.25, 0.50, 1.00)
)

fig4_combined <- (fig4b / fig4c) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

fig4_combined
