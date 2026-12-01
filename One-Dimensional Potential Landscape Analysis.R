
# ============================================================
# One-Dimensional Potential Landscape Analysis
# ============================================================

library(ggplot2)
library(ggrepel)

# 1. Read input data
data <- read.table(
  "food_web_nmds_coordinates.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

nmds1_data <- data$NMDS1

if (anyNA(nmds1_data) || !all(is.finite(nmds1_data))) {
  stop("NMDS1 contains missing or invalid values.")
}

# 2. Kernel density estimation
set.seed(123)

density_result <- density(
  nmds1_data,
  na.rm = TRUE,
  adjust = 1.2
)

x_range <- seq(
  min(nmds1_data) - 0.2,
  max(nmds1_data) + 0.2,
  length.out = 100
)

# 3. Interpolate probability density values
calculate_density_pdf <- function(x, density_obj) {
  
  pdf_values <- approx(
    density_obj$x,
    density_obj$y,
    xout = x,
    rule = 2
  )$y
  
  pdf_values <- pmax(pdf_values, 1e-10)
  
  return(pdf_values)
}

pdf_values <- calculate_density_pdf(
  x_range,
  density_result
)

results <- data.frame(
  NMDS1 = x_range,
  PDF = pdf_values
)

# 4. Calculate standardized potential barrier
sigma <- sd(nmds1_data)
sigma_sq <- sigma^2

results$log_PDF <- log(results$PDF)
results$U_prime <- -0.5 * results$log_PDF

# 5. Identify stable states and barriers
find_extrema <- function(y, type = "min") {
  
  if (type == "min") {
    
    extrema <- which(
      diff(sign(diff(y))) == 2
    ) + 1
    
    if (length(extrema) == 0) {
      extrema <- which.min(y)
    }
    
  } else {
    
    extrema <- which(
      diff(sign(diff(y))) == -2
    ) + 1
    
    if (length(extrema) == 0) {
      extrema <- which.max(y)
    }
  }
  
  return(extrema)
}

stable_states <- find_extrema(
  results$U_prime,
  "min"
)

barriers <- find_extrema(
  results$U_prime,
  "max"
)

# 6. Plot one-dimensional potential landscape
p_landscape <- ggplot(
  results,
  aes(x = NMDS1, y = U_prime)
) +
  geom_line(
    color = "#2E8B57",
    linewidth = 1.5,
    alpha = 0.8
  ) +
  geom_point(
    data = results[stable_states, ],
    aes(x = NMDS1, y = U_prime),
    color = "#DC143C",
    size = 5,
    shape = 19
  ) +
  geom_point(
    data = results[barriers, ],
    aes(x = NMDS1, y = U_prime),
    color = "#FF8C00",
    size = 5,
    shape = 17
  ) +
  geom_text_repel(
    data = results[stable_states, ],
    aes(
      label = paste0(
        "S", seq_along(stable_states),
        "\nNMDS1 = ", round(NMDS1, 3)
      )
    ),
    color = "#DC143C",
    size = 4,
    nudge_y = -max(results$U_prime) * 0.15,
    box.padding = 0.4,
    min.segment.length = 0
  ) +
  geom_text_repel(
    data = results[barriers, ],
    aes(
      label = paste0(
        "B", seq_along(barriers),
        "\nNMDS1 = ", round(NMDS1, 3)
      )
    ),
    color = "#FF8C00",
    size = 4,
    nudge_y = max(results$U_prime) * 0.15,
    box.padding = 0.4,
    min.segment.length = 0
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_line(
      color = "grey90",
      linewidth = 0.3
    ),
    panel.grid.minor = element_blank(),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 16
    ),
    axis.title = element_text(face = "bold"),
    plot.background = element_rect(
      fill = "white",
      color = NA
    ),
    plot.margin = margin(20, 20, 20, 20),
    legend.position = "none"
  ) +
  labs(
    title = "One-Dimensional Potential Landscape",
    subtitle = paste0(
      "Bandwidth = ", round(density_result$bw, 4),
      " | Stable states = ", length(stable_states),
      " | Barriers = ", length(barriers)
    ),
    x = "NMDS1",
    y = "Standardized Potential Barrier (U')"
  )

print(p_landscape)

# 7. Calculate original sample-level PDF and U'
original_pdf <- calculate_density_pdf(
  nmds1_data,
  density_result
)

original_results <- data.frame(
  Sample = if ("Sample" %in% colnames(data)) {
    data$Sample
  } else {
    seq_along(nmds1_data)
  },
  NMDS1 = nmds1_data,
  PDF = original_pdf,
  log_PDF = log(original_pdf),
  U_prime = -0.5 * log(original_pdf)
)

# 8. Export stable states and barriers
key_points <- data.frame(
  Type = c(
    rep("Stable_State", length(stable_states)),
    rep("Barrier", length(barriers))
  ),
  Label = c(
    paste0("S", seq_along(stable_states)),
    paste0("B", seq_along(barriers))
  ),
  NMDS1 = c(
    results$NMDS1[stable_states],
    results$NMDS1[barriers]
  ),
  PDF = c(
    results$PDF[stable_states],
    results$PDF[barriers]
  ),
  U_prime = c(
    results$U_prime[stable_states],
    results$U_prime[barriers]
  )
)

# 9. Export results
write.csv(
  results,
  "food_web_potential_landscape_data.csv",
  row.names = FALSE
)

write.csv(
  original_results,
  "food_web_sample_potential_values.csv",
  row.names = FALSE
)

write.csv(
  key_points,
  "food_web_stable_states_and_barriers.csv",
  row.names = FALSE
)

ggsave(
  "food_web_one_dimensional_potential_landscape.pdf",
  p_landscape,
  width = 12,
  height = 8,
  bg = "white"
)

ggsave(
  "food_web_one_dimensional_potential_landscape.png",
  p_landscape,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)

cat("One-dimensional potential landscape analysis completed.\n")
