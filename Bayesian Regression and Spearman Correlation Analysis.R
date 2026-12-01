
# ============================================================
# Bayesian Regression and Spearman Correlation Analysis
# ============================================================

# 1. Load packages
library(tidyverse)
library(brms)
library(ggridges)
library(patchwork)
library(bayestestR)
library(scales)

set.seed(123)

# ============================================================
# 2. Read input data
# ============================================================

df_raw <- read.delim(
  "model_input_data.txt",
  sep = "\t",
  row.names = 1,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_variables <- c(
  "fun", "xj", "ys", "pre", "GBU"
)

if (!all(required_variables %in% colnames(df_raw))) {
  stop("Required variables are missing from input data.")
}

if (!all(vapply(df_raw, is.numeric, logical(1)))) {
  stop("All model variables must be numeric.")
}

if (anyNA(df_raw) || !all(is.finite(as.matrix(df_raw)))) {
  stop("Missing or invalid values detected in input data.")
}

if (any(vapply(df_raw, sd, numeric(1)) == 0)) {
  stop("Constant variables detected in input data.")
}

# ============================================================
# 3. Standardize variables
# ============================================================

df_scaled <- df_raw %>%
  mutate(
    across(
      everything(),
      ~ as.numeric(scale(.x))
    )
  )

# ============================================================
# 4. Bayesian regression model
# ============================================================

cat("Running Bayesian regression model...\n")

model_formula <- bf(
  fun ~ xj + ys + pre + GBU
)

fit <- brm(
  formula = model_formula,
  data = df_scaled,
  family = gaussian(),
  chains = 4,
  iter = 5500,
  refresh = 0,
  seed = 123
)

cat("Bayesian regression completed.\n")

# ============================================================
# 5. Bayesian R-squared
# ============================================================

r2_res <- bayes_R2(
  fit,
  summary = TRUE
)

print(r2_res)

r2_mean <- r2_res[1, "Estimate"]
r2_low <- r2_res[1, "Q2.5"]
r2_high <- r2_res[1, "Q97.5"]

subtitle_text <- bquote(
  italic(R)^2 * ": " *
    .(sprintf("%.3f", r2_mean)) ~
    "(95% CI [" *
    .(sprintf("%.3f", r2_low)) * ", " *
    .(sprintf("%.3f", r2_high)) * "])"
)

# ============================================================
# 6. Extract posterior distributions
# ============================================================

posterior_draws <- posterior::as_draws_df(fit) %>%
  select(
    starts_with("b_"),
    -any_of("b_Intercept")
  ) %>%
  pivot_longer(
    cols = everything(),
    names_to = "Parameter",
    values_to = "Value"
  ) %>%
  mutate(
    Parameter = str_remove(
      Parameter,
      "^b_"
    )
  )

# ============================================================
# 7. Summarize Bayesian regression results
# ============================================================

bayes_result_table <- posterior_draws %>%
  group_by(Parameter) %>%
  summarise(
    Estimate_Mean = mean(Value),
    CI_Low = quantile(Value, 0.025),
    CI_High = quantile(Value, 0.975),
    pd = max(
      mean(Value > 0),
      mean(Value < 0)
    ),
    .groups = "drop"
  ) %>%
  mutate(
    Significance = case_when(
      pd >= 0.999 ~ "***",
      pd >= 0.99 ~ "**",
      pd >= 0.975 ~ "*",
      TRUE ~ "ns"
    ),
    pd_percent = scales::percent(
      pd,
      accuracy = 0.1
    )
  ) %>%
  arrange(
    desc(abs(Estimate_Mean))
  )

print(bayes_result_table)

write.csv(
  bayes_result_table,
  "bayesian_regression_results.csv",
  row.names = FALSE
)

# ============================================================
# 8. Prepare posterior distribution plot
# ============================================================

order_levels <- bayes_result_table$Parameter

plot_data_left <- posterior_draws %>%
  mutate(
    Parameter = factor(
      Parameter,
      levels = order_levels
    )
  )

stats_left <- bayes_result_table %>%
  mutate(
    Parameter = factor(
      Parameter,
      levels = order_levels
    ),
    direction = ifelse(
      Estimate_Mean > 0,
      "Positive",
      "Negative"
    ),
    x_pos = ifelse(
      Estimate_Mean > 0,
      0.8,
      -0.8
    )
  )

# ============================================================
# 9. Spearman correlation analysis
# ============================================================

correlation_results <- lapply(
  setdiff(colnames(df_raw), "fun"),
  function(variable) {
    
    x <- df_raw[[variable]]
    y <- df_raw$fun
    
    valid <- complete.cases(x, y)
    
    x <- x[valid]
    y <- y[valid]
    
    if (
      length(x) < 3 ||
      sd(x) == 0 ||
      sd(y) == 0
    ) {
      
      return(
        data.frame(
          Parameter = variable,
          r = NA_real_,
          p_val = NA_real_
        )
      )
    }
    
    test <- suppressWarnings(
      cor.test(
        x,
        y,
        method = "spearman",
        exact = FALSE
      )
    )
    
    data.frame(
      Parameter = variable,
      r = unname(test$estimate),
      p_val = test$p.value
    )
  }
) %>%
  bind_rows()

plot_data_right <- correlation_results %>%
  mutate(
    Parameter = factor(
      Parameter,
      levels = order_levels
    ),
    stars = case_when(
      is.na(p_val) ~ "",
      p_val < 0.001 ~ "***",
      p_val < 0.01 ~ "**",
      p_val < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

write.csv(
  correlation_results,
  "spearman_correlation_results.csv",
  row.names = FALSE
)

# ============================================================
# 10. Left panel: Posterior distribution plot
# ============================================================

p_left <- ggplot(
  plot_data_left,
  aes(
    x = Value,
    y = Parameter
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_density_ridges_gradient(
    aes(
      fill = after_stat(x > 0)
    ),
    scale = 0.8,
    rel_min_height = 0.01
  ) +
  geom_text(
    data = stats_left,
    aes(
      x = x_pos,
      y = Parameter,
      label = pd_percent,
      color = direction
    ),
    nudge_y = 0.55,
    size = 3.5,
    fontface = "bold"
  ) +
  scale_fill_manual(
    values = c(
      "FALSE" = "#4E9BA8",
      "TRUE" = "#E67E89"
    ),
    guide = "none"
  ) +
  scale_color_manual(
    values = c(
      "Negative" = "#4E9BA8",
      "Positive" = "#E67E89"
    ),
    guide = "none"
  ) +
  scale_x_continuous(
    limits = c(-1.2, 1.2)
  ) +
  labs(
    x = "Posterior Distributions",
    y = NULL
  ) +
  theme_bw()

# ============================================================
# 11. Right panel: Spearman correlation heatmap
# ============================================================

p_right <- ggplot(
  plot_data_right,
  aes(
    x = "Correlation",
    y = Parameter
  )
) +
  geom_tile(
    aes(fill = r),
    color = "black",
    width = 0.9,
    height = 0.9
  ) +
  geom_text(
    aes(label = stars),
    size = 6,
    color = "black",
    vjust = 0.75
  ) +
  scale_fill_gradient2(
    low = "#4E9BA8",
    mid = "white",
    high = "#E67E89",
    midpoint = 0,
    limits = c(-1, 1),
    name = "Spearman r"
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    plot.margin = margin(
      l = 0,
      r = 30
    )
  ) +
  coord_fixed(
    ratio = 1
  )

# ============================================================
# 12. Combine plots
# ============================================================

final_plot <- p_left + p_right +
  plot_layout(
    widths = c(3, 1)
  ) +
  plot_annotation(
    title = "Relative Importance of Predictors on fun",
    subtitle = subtitle_text,
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 16
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 12
      )
    )
  )

print(final_plot)

# ============================================================
# 13. Export figures
# ============================================================

ggsave(
  "bayesian_regression_results.pdf",
  final_plot,
  width = 12,
  height = 8,
  bg = "white"
)

ggsave(
  "bayesian_regression_results.png",
  final_plot,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)

# ============================================================
# 14. Export model results
# ============================================================

write.csv(
  as.data.frame(r2_res),
  "bayesian_regression_R2.csv",
  row.names = FALSE
)

write.csv(
  posterior::as_draws_df(fit),
  "bayesian_regression_posterior_draws.csv",
  row.names = FALSE
)

saveRDS(
  fit,
  "bayesian_regression_model.rds"
)

cat("Bayesian regression analysis completed.\n")
