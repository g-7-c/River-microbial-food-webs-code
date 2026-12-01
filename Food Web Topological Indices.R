
# ============================================================
# Food Web Topological Indices
# ============================================================

library(igraph)
library(multiweb)

# 1. Read input data
adjacency <- read.csv(
  "food_web_adjacency_matrix.csv",
  row.names = 1,
  check.names = FALSE
)

otu <- read.csv(
  "sample_taxa_matrix.csv",
  row.names = 1,
  check.names = FALSE
)

adjacency <- as.matrix(adjacency)

# 2. Validate input matrices
if (!identical(rownames(adjacency), colnames(adjacency))) {
  stop("Row and column names of the adjacency matrix must match.")
}

if (!all(rownames(otu) %in% rownames(adjacency))) {
  stop("Some taxa in the OTU matrix are absent from the food web.")
}

if (!all(adjacency %in% c(0, 1))) {
  stop("The adjacency matrix must contain only 0 and 1.")
}

# 3. Construct the directed food web
g <- graph_from_adjacency_matrix(
  adjacency,
  mode = "directed",
  weighted = NULL,
  diag = FALSE
)

# 4. Calculate topological indices for each sample
results <- lapply(colnames(otu), function(sample_name) {
  
  selected_taxa <- rownames(otu)[otu[[sample_name]] != 0]
  
  sub_g <- induced_subgraph(
    g,
    vids = intersect(selected_taxa, V(g)$name)
  )
  
  # Calculate food web indices
  indices <- multiweb::calc_topological_indices(sub_g)
  
  # Calculate modularity using an undirected projection
  undirected_g <- as.undirected(
    sub_g,
    mode = "collapse"
  )
  
  modularity_value <- if (
    vcount(undirected_g) > 1 && ecount(undirected_g) > 0
  ) {
    community <- cluster_fast_greedy(undirected_g)
    modularity(undirected_g, membership(community))
  } else {
    NA_real_
  }
  
  # Calculate graph density
  graph_density_value <- edge_density(
    sub_g,
    loops = FALSE
  )
  
  data.frame(
    sample_name = sample_name,
    average_degree = indices$LD[1],
    graph_density = graph_density_value,
    connectance = indices$Connectance[1],
    modularity = modularity_value,
    maximum_trophic_level = indices$TLmax[1],
    generality = indices$Generality[1],
    vulnerability = indices$Vulnerability[1],
    omnivory = indices$Omnivory[1]
  )
})

# 5. Combine results
food_web_indices <- do.call(rbind, results)

rownames(food_web_indices) <- NULL

# 6. Export results
write.csv(
  food_web_indices,
  "food_web_topological_indices.csv",
  row.names = FALSE
)