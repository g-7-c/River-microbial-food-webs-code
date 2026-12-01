
# ============================================================
# Two-Dimensional Potential Landscape Analysis
# ============================================================

library(readxl)
library(earlywarnings)
library(ggplot2)

# 1. Read input data
data <- read_excel("environmental_stress_data.xlsx")

# 2. Calculate two-dimensional potential landscape
res <- movpotential_ews(
  data$MDS1,
  data$PC1,
  grid.size = 100,
  bw = "nrd",
  bw.adjust = 0.93,
  detection.threshold = 0.05,
  plot.cutoff = 0.5,
  plot.contours = TRUE,
  bins = NULL
)

# 3. Extract potential landscape data
data_p <- data.frame(
  x = res$res$pars[, 1],
  y = res$res$xis[1, ],
  z = res$res$maxs
)

data_p1 <- data.frame(
  ES = rep(data_p$x, times = 100),
  NMDS1 = rep(data_p$y, each = 100),
  value = as.vector(res$res$maxs)
)

filtered_data_p <- data_p1[
  data_p1$value == 1,
]

# 4. Plot two-dimensional potential landscape
potential_plot <- PlotPotential(
  res$res,
  title = "",
  ylab.text = "NMDS1",
  xlab.text = "Environmental stress",
  cutoff = 0.5,
  plot.contours = TRUE,
  binwidth = 0.11
) +
  scale_fill_gradient(
    high = "#EEE6D8",
    low = "#6A8F6B"
  ) +
  geom_point(
    data = filtered_data_p,
    aes(ES, NMDS1),
    size = 3
  ) +
  theme(
    axis.text.x = element_text(size = 20),
    axis.text.y = element_text(size = 20),
    axis.title.x = element_text(size = 25),
    axis.title.y = element_text(size = 25),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 20),
    legend.title = element_text(size = 20)
  )

print(potential_plot)
