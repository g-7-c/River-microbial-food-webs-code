
# ============================================================
# Food Web Structural State Analysis
# NMDS, GMM, Bimodality and Potential Analysis
# ============================================================

# 1. Load packages
library(vegan)
library(ggplot2)
library(microbiome)
library(mclust)
library(patchwork)

set.seed(123)

# ============================================================
# 2. Read input data
# ============================================================

otu_matrix <- as.matrix(
  read.delim(
    "food_web_topological_indices.txt",
    row.names = 1,
    sep = "\t",
    check.names = FALSE
  )
)

group_info <- read.delim(
  "habitat_groups.txt",
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

colnames(group_info) <- c("Sample", "Group")

# ============================================================
# 3. NMDS analysis
# ============================================================

otu_transposed <- t(otu_matrix)

dist_matrix <- vegdist(
  otu_transposed,
  method = "bray"
)

nmds_result <- metaMDS(
  dist_matrix,
  k = 2,
  trymax = 100,
  trace = FALSE
)

nmds_scores <- as.data.frame(
  scores(nmds_result, display = "sites")
)

colnames(nmds_scores) <- c("NMDS1", "NMDS2")

nmds_scores$Sample <- rownames(nmds_scores)

# ============================================================
# 4. Merge habitat information
# ============================================================

nmds_scores <- merge(
  nmds_scores,
  group_info,
  by = "Sample",
  all.x = TRUE
)

missing_groups <- is.na(nmds_scores$Group)

if (any(missing_groups)) {
  print(nmds_scores$Sample[missing_groups])
  stop("Some samples have no habitat group information.")
}

nmds_scores$Group <- as.factor(nmds_scores$Group)

nmds1_scores <- nmds_scores$NMDS1
names(nmds1_scores) <- nmds_scores$Sample

group_levels <- levels(nmds_scores$Group)

# ============================================================
# 5. Overall structural state analysis
# ============================================================

gmm_overall <- Mclust(
  nmds1_scores,
  G = 1:3,
  verbose = FALSE
)

bimod_overall <- microbiome::bimodality(
  nmds1_scores,
  method = "potential_analysis",
  bs.iter = 500,
  peak.threshold = 1,
  verbose = TRUE
)

pa_overall <- microbiome::potential_analysis(
  nmds1_scores,
  bs.iter = 100
)

# ============================================================
# 6. Habitat-specific structural state analysis
# ============================================================

group_results <- list()

for (group in group_levels) {
  
  group_scores <- nmds1_scores[
    nmds_scores$Group == group
  ]
  
  gmm_group <- Mclust(
    group_scores,
    G = 1:3,
    verbose = FALSE
  )
  
  bimod_group <- microbiome::bimodality(
    group_scores,
    method = "potential_analysis",
    bs.iter = 500,
    peak.threshold = 1,
    verbose = FALSE
  )
  
  pa_group <- microbiome::potential_analysis(
    group_scores,
    bs.iter = 100
  )
  
  group_results[[group]] <- list(
    scores = group_scores,
    gmm = gmm_group,
    bimodality = bimod_group,
    potential = pa_group,
    n = length(group_scores),
    mean = mean(group_scores),
    sd = sd(group_scores),
    range = range(group_scores)
  )
}

# ============================================================
# 7. Structural state distribution plots
# ============================================================

nmds1_range <- range(
  nmds1_scores,
  na.rm = TRUE
)

range_extension <- diff(nmds1_range) * 0.15

nmds1_range_expanded <- c(
  nmds1_range[1] - range_extension,
  nmds1_range[2] + range_extension
)

group_colors <- c(
  "Q" = "#A7D49C",
  "S" = "#B8A9C9"
)

group_colors <- group_colors[group_levels]

available_shapes <- c(16, 17, 15, 18, 19, 8, 11, 12)

group_shapes <- available_shapes[
  seq_along(group_levels)
]

names(group_shapes) <- group_levels

# 7.1 Group-specific density plots
density_plots_list <- list()

for (i in seq_along(group_levels)) {
  
  group <- group_levels[i]
  group_data <- group_results[[group]]
  
  dens <- density(
    group_data$scores,
    na.rm = TRUE,
    adjust = 1.2
  )
  
  dens_data <- data.frame(
    x = dens$x,
    y = dens$y
  )
  
  y_max <- max(dens_data$y, na.rm = TRUE)
  
  p <- ggplot(
    dens_data,
    aes(x = x, y = y)
  ) +
    geom_line(
      color = group_colors[group],
      linewidth = 1.2
    ) +
    geom_area(
      fill = group_colors[group],
      alpha = 0.3
    ) +
    labs(
      x = "NMDS1",
      y = "Density",
      title = paste0(
        group,
        " (n = ",
        group_data$n,
        ")"
      )
    ) +
    coord_cartesian(
      xlim = nmds1_range_expanded,
      ylim = c(0, y_max * 1.1)
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 11,
        color = group_colors[group]
      ),
      axis.title = element_text(size = 9),
      axis.text = element_text(size = 8),
      panel.grid = element_blank()
    )
  
  if (
    !is.null(group_data$potential$minima) &&
    length(group_data$potential$minima) > 0
  ) {
    
    critical_point <- group_data$potential$minima[1]
    
    p <- p +
      geom_vline(
        xintercept = critical_point,
        color = "red",
        linetype = "dashed",
        linewidth = 0.8
      ) +
      annotate(
        "text",
        x = critical_point,
        y = y_max * 0.9,
        label = sprintf(
          "Critical point\n%.3f",
          critical_point
        ),
        hjust = ifelse(
          critical_point < mean(nmds1_range),
          1.1,
          -0.1
        ),
        vjust = 1,
        color = "red",
        size = 3
      )
  }
  
  if (group_data$gmm$G > 1) {
    
    for (comp in seq_len(group_data$gmm$G)) {
      
      comp_mean <- group_data$gmm$parameters$mean[comp]
      comp_prop <- group_data$gmm$parameters$pro[comp]
      
      p <- p +
        geom_vline(
          xintercept = comp_mean,
          color = "blue",
          linetype = "dotted",
          linewidth = 0.6,
          alpha = 0.7
        ) +
        annotate(
          "text",
          x = comp_mean,
          y = y_max * (0.2 + (comp - 1) * 0.15),
          label = sprintf(
            "GMM%d\n(%.2f)",
            comp,
            comp_prop
          ),
          color = "blue",
          size = 2.5
        )
    }
  }
  
  subtitle_text <- sprintf(
    "Mean: %.3f | Bimodality: %.3f | Components: %d",
    group_data$mean,
    group_data$bimodality,
    group_data$gmm$G
  )
  
  density_plots_list[[i]] <- p +
    labs(subtitle = subtitle_text) +
    theme(
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 8
      )
    )
}

if (length(density_plots_list) == 2) {
  
  combined_density_plots <-
    density_plots_list[[1]] |
    density_plots_list[[2]]
  
} else {
  
  combined_density_plots <- wrap_plots(
    density_plots_list,
    ncol = min(length(group_levels), 3)
  )
}

# 7.2 NMDS ordination plot
nmds_plot <- ggplot(
  nmds_scores,
  aes(
    x = NMDS1,
    y = NMDS2,
    shape = Group,
    color = Group
  )
) +
  geom_point(
    size = 3.5,
    alpha = 0.8
  ) +
  scale_shape_manual(values = group_shapes) +
  scale_color_manual(values = group_colors) +
  labs(
    x = "NMDS1",
    y = "NMDS2",
    caption = paste(
      "NMDS stress:",
      round(nmds_result$stress, 4)
    )
  ) +
  coord_cartesian(
    xlim = nmds1_range_expanded
  ) +
  theme_bw() +
  theme(
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 9),
    panel.grid = element_blank(),
    plot.caption = element_text(
      size = 9,
      hjust = 0.5
    ),
    legend.position = "bottom",
    legend.title = element_blank()
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    alpha = 0.3
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    alpha = 0.3
  )

if (
  !is.null(pa_overall$minima) &&
  length(pa_overall$minima) > 0
) {
  
  nmds_plot <- nmds_plot +
    geom_vline(
      xintercept = pa_overall$minima[1],
      color = "red",
      linewidth = 1,
      alpha = 0.6
    )
}

# 7.3 Combine plots
final_plot <- combined_density_plots / nmds_plot +
  plot_layout(heights = c(0.6, 0.4))

print(final_plot)

# ============================================================
# 8. Export results
# ============================================================

write.table(
  nmds_scores,
  "food_web_nmds_coordinates.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

results_summary <- data.frame(
  Group = group_levels,
  
  Sample_Size = sapply(
    group_levels,
    function(g) group_results[[g]]$n
  ),
  
  Mean_NMDS1 = sapply(
    group_levels,
    function(g) round(group_results[[g]]$mean, 4)
  ),
  
  SD_NMDS1 = sapply(
    group_levels,
    function(g) round(group_results[[g]]$sd, 4)
  ),
  
  GMM_Components = sapply(
    group_levels,
    function(g) group_results[[g]]$gmm$G
  ),
  
  Bimodality_Score = sapply(
    group_levels,
    function(g) round(group_results[[g]]$bimodality, 4)
  ),
  
  Critical_Point = sapply(
    group_levels,
    function(g) {
      
      minima <- group_results[[g]]$potential$minima
      
      if (!is.null(minima) && length(minima) > 0) {
        return(round(minima[1], 4))
      }
      
      NA_real_
    }
  )
)

write.table(
  results_summary,
  "food_web_group_state_results.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

overall_summary <- data.frame(
  Metric = c(
    "Total_Samples",
    "NMDS_Stress",
    "Overall_Bimodality",
    "Overall_GMM_Components",
    "Overall_Critical_Point"
  ),
  
  Value = c(
    nrow(nmds_scores),
    nmds_result$stress,
    bimod_overall,
    gmm_overall$G,
    
    if (
      !is.null(pa_overall$minima) &&
      length(pa_overall$minima) > 0
    ) {
      pa_overall$minima[1]
    } else {
      NA_real_
    }
  )
)

write.table(
  overall_summary,
  "food_web_overall_state_results.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# GMM parameters
for (group in group_levels) {
  
  model <- group_results[[group]]$gmm
  
  if (model$G > 1) {
    
    gmm_params <- data.frame(
      Group = group,
      Component = seq_len(model$G),
      Proportion = round(model$parameters$pro, 4),
      Mean = round(model$parameters$mean, 4),
      Variance = round(
        model$parameters$variance$sigmasq,
        4
      )
    )
    
    write.table(
      gmm_params,
      paste0(
        "food_web_gmm_parameters_",
        group,
        ".txt"
      ),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
  }
}

# Save plots
ggsave(
  "food_web_structural_state_analysis.pdf",
  final_plot,
  width = 14,
  height = 10,
  bg = "white"
)

ggsave(
  "food_web_structural_state_analysis.png",
  final_plot,
  width = 14,
  height = 10,
  bg = "white",
  dpi = 300
)

cat("Food web structural state analysis completed.\n")
