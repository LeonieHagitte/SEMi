
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)
library(patchwork)

ink <- "#343231"

method_levels <- c(
  "MNLFA linear",
  "MNLFA quadratic",
  "SEM Tree"
)

decision_levels <- c(
  "Metric-stage rejection",
  "Scalar-stage rejection",
  "Invariance retained"
)

decision_colors <- c(
  "Metric-stage rejection" = "#64748b",
  "Scalar-stage rejection" = "#0d9488",
  "Invariance retained" = "#e5a44d"
)

# 1. Construct final sequential decisions
fig4_reps <- eval_main %>%
  filter(N == 1000) %>%
  mutate(
    popmodel = as.character(popmodel),
    moderator = as.character(moderator),
    method = factor(
      as.character(method),
      levels = c("MNLFA", "MNLFAQ", "SEMTREE"),
      labels = method_levels
    ),
    decision = case_when(
      metric_reject == TRUE ~ "Metric-stage rejection",
      metric_reject == FALSE &
        scalar_reject == TRUE ~ "Scalar-stage rejection",
      metric_reject == FALSE &
        scalar_reject == FALSE ~ "Invariance retained",
      TRUE ~ NA_character_
    ),
    decision = factor(decision, levels = decision_levels)
  )

# 2. Select simulation conditions
fig4_dat <- fig4_reps %>%
  filter(
    (
      popmodel == "0" &
        moderator == "linear" &
        delta_lambda == 0.2 &
        delta_nu == 0.5
    ) |
      (
        popmodel == "1.1" &
          moderator %in% c("linear", "quadratic", "sigmoid") &
          delta_nu == 0.5
      ) |
      (
        popmodel == "1.11" &
          moderator %in% c("linear", "quadratic", "sigmoid") &
          delta_lambda == 0.2
      )
  ) %>%
  mutate(
    condition = factor(
      popmodel,
      levels = c("0", "1.1", "1.11"),
      labels = c(
        "Complete invariance",
        "Metric-only MNI",
        "Scalar-only MNI"
      )
    ),
    moderator = factor(
      moderator,
      levels = c("linear", "quadratic", "sigmoid"),
      labels = c("Linear", "Quadratic", "Sigmoid")
    ),
    effect = case_when(
      popmodel == "0" ~ "Null",
      popmodel == "1.1" ~ sprintf("%.2f", delta_lambda),
      popmodel == "1.11" ~ sprintf("%.2f", delta_nu)
    )
  )

# 3. Calculate proportions using all evaluable replications
fig4_summary <- fig4_dat %>%
  group_by(condition, moderator, effect, method) %>%
  summarise(
    n_total = n(),
    n_eval = sum(!is.na(decision)),
    .groups = "drop"
  ) %>%
  left_join(
    fig4_dat %>%
      filter(!is.na(decision)) %>%
      count(
        condition, moderator, effect, method, decision,
        name = "n",
        .drop = TRUE
      ),
    by = c("condition", "moderator", "effect", "method")
  ) %>%
  complete(
    nesting(
      condition, moderator, effect, method,
      n_total, n_eval
    ),
    decision = factor(decision_levels, levels = decision_levels),
    fill = list(n = 0)
  ) %>%
  mutate(
    proportion = if_else(n_eval > 0, n / n_eval, NA_real_)
  )
# 4. Plot theme
fig4_theme <- theme_pub() +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.text = element_text(size = 9, colour = ink),
    strip.background = element_blank(),
    strip.text = element_text(size = 10),
    legend.position = "bottom",
    legend.title = element_blank(),
    plot.title = element_text(size = 11, face = "bold")
  )

# 5. Plotting function
plot_seq_decisions <- function(data, title) {
  
  ggplot(
    data,
    aes(
      x = effect,
      y = proportion,
      fill = decision
    )
  ) +
    geom_col(
      width = 0.75,
      colour = "white",
      linewidth = 0.15
    ) +
    scale_fill_manual(
      values = decision_colors,
      breaks = decision_levels,
      drop = FALSE
    ) +
    scale_y_continuous(
      labels = percent_format(),
      breaks = c(0, 0.25, 0.5, 0.75, 1),
      limits = c(0, 1),
      expand = expansion(mult = c(0, 0.01))
    ) +
    facet_grid(
      method ~ moderator,
      drop = TRUE
    ) +
    labs(
      title = title,
      x = "Effect magnitude",
      y = "Proportion of replications"
    ) +
    fig4_theme
}

# A. Complete invariance
# Only one representative null DGP
fig4a <- ggplot(
  fig4_summary %>%
    filter(condition == "Complete invariance"),
  aes(
    x = method,
    y = proportion,
    fill = decision
  )
) +
  geom_col(
    width = 0.65,
    colour = "white",
    linewidth = 0.15
  ) +
  scale_fill_manual(
    values = decision_colors,
    breaks = decision_levels,
    drop = FALSE
  ) +
  scale_y_continuous(
    labels = percent_format(),
    limits = c(0, 1),
    expand = expansion(mult = c(0, 0.01))
  ) +
  labs(
    title = "A. Complete invariance",
    x = NULL,
    y = "Proportion of replications"
  ) +
  fig4_theme

# B. Metric-only MNI
fig4b <- plot_seq_decisions(
  fig4_summary %>%
    filter(condition == "Metric-only MNI"),
  "B. Metric-only noninvariance"
)

# C. Scalar-only MNI
fig4c <- plot_seq_decisions(
  fig4_summary %>%
    filter(condition == "Scalar-only MNI"),
  "C. Scalar-only noninvariance"
)

# Show separately to preserve readability
fig4a
fig4b
fig4c

###############################################################################


library(dplyr)
library(ggplot2)
library(scales)
library(patchwork)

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

fig4a <- plot_reach(
  reach_summary %>%
    filter(condition == "Metric-only MNI"),
  "A. Metric-only noninvariance",
  expression(delta[lambda]),
  c(0.10, 0.20, 0.30)
)

fig4b <- plot_reach(
  reach_summary %>%
    filter(condition == "Scalar-only MNI"),
  "B. Scalar-only noninvariance",
  expression(delta[nu]),
  c(0.25, 0.50, 1.00)
)



fig4_combined <- (fig4a / fig4b) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

fig4_combined

# Save updated Figure 4
saveRDS(
  fig4_combined,
  "C:/Users/Leonie.Hagitte/Desktop/gh/SEMi/future_build/results/figure4.rds"
)

saveRDS(
  reach_summary,
  "C:/Users/Leonie.Hagitte/Desktop/gh/SEMi/future_build/results/figure4_reach_summary.rds"
)
