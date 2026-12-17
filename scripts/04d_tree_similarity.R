############################## LOAD LIBRARIES ##################################

library(ape) # read.tree
library(ggtree)
library(patchwork)
library(phangorn) # RF.dist
library(phytools) # reroot
library(readxl) # read_excel function
library(tidyverse)
library(TreeDist) # MatchingSplitDistance


################################# CONFIG #######################################

getwd()
trim_options <- c("clipkit", "clipkit2", "trimal")
threshold_options <- c("33", "75", "90", "95", "98", "99", "100")
#trim_options <- c("clipkit2", "trimal")
#threshold_options <- c("33", "75", "90", "95")
dataset_df <- expand.grid(trim_options, threshold_options)
dataset_options <- paste(dataset_df$Var1, dataset_df$Var2, sep = "-")
dataset_options <- dataset_options[order(dataset_df$Var1, as.numeric(dataset_df$Var2))]
data_dir <- file.path("data", "tree_distance")
figures_dir <- file.path("figs", "tree_distance")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)


############################ HELPER FUNCTIONS ##################################

# Rename tips
rename_tips <- function(tree, samples) {
  tree$tip.label <- samples$Tree_Formatted[match(tree$tip.label, samples$Tree_Original)]
  tree
}

# Discover available trees across all datasets
discover_trees <- function(dataset_options) {
  astral_index <- tibble(
    tree_id = dataset_options,
    tree_type = "astral",
    tree_file = file.path("phylo", "coalescence", dataset_options, "astral_species.tree")
  )
  concat_index <- tibble(
    tree_id = dataset_options,
    tree_type = "concat",
    tree_file = file.path("phylo", "concat", dataset_options, "concat.treefile")
  )
  bind_rows(astral_index, concat_index) |>
    mutate(exists = file.exists(tree_file)) |>
    filter(exists) |>
    select(tree_id, tree_type, tree_file)
}

# Root trees
root_by_outgroup_mrca <- function(tr, outgroups) {
  
  # Check that all outgroups are present
  missing <- setdiff(outgroups, tr$tip.label)
  if (length(missing) > 0) {
    warning("Missing outgroup taxa: ", paste(missing, collapse = ", "))
    return(NULL)
  }
  
  # Find MRCA of the three outgroup taxa
  mrca_node <- ape::getMRCA(tr, outgroups)
  if (is.null(mrca_node) || is.na(mrca_node)) {
    warning("Could not identify outgroup MRCA")
    return(NULL)
  }
  
  # The reroot position is an absolute distance (not a fraction) from the node;
  # use the subtending edge length to split it at the given fraction
  edge_len <- tr$edge.length[tr$edge[, 2] == mrca_node]
  if (length(edge_len) != 1) {
    warning("Outgroup MRCA has no subtending edge")
    return(NULL)
  }
  
  # Root at the MRCA
  tr_rooted <- reroot(tr, node.number = mrca_node, position = edge_len * 0.5)
  tr_rooted
}

# Calculate Robinson–Foulds (RF) distance
rf_distance_pair <- function(tree1, tree2, normalize = TRUE) {
  shared <- intersect(tree1$tip.label, tree2$tip.label)
  if (length(shared) < 4) {return(NA_real_)}
  t1 <- keep.tip(tree1, shared)
  t2 <- keep.tip(tree2, shared)
  RF.dist(t1, t2, normalize = normalize)
}

# Calculate Matching Split Distance 
ms_distance_pair <- function(tree1, tree2) {
  shared <- intersect(tree1$tip.label, tree2$tip.label)
  if (length(shared) < 4) {return(NA_real_)}
  t1 <- keep.tip(tree1, shared)
  t2 <- keep.tip(tree2, shared)
  MatchingSplitDistance(t1, t2)
}

# Collapse a tree to genus level
collapse_tree_by_genus <- function(tr, tip_genus) {
  
  # Get genus for each tip (ordered according to tip order)
  genus_map <- tip_genus$Tax_Genus[match(tr$tip.label, tip_genus$Tree_Formatted)]
  genera <- unique(genus_map)
  
  # Store non-monophyletic genera
  nonmono <- list()
  
  # Require every genus to be monophyletic
  #   For every genus, get tip labels, find MRCA and its descendants, and 
  #   compare descents to genus tip labels to make sure they are the same 
  for (genus in genera) {
    genus_tips <- tr$tip.label[genus_map == genus]
    if (length(genus_tips) > 1) {
      mrca <- ape::getMRCA(tr, genus_tips)
      descendants <- ape::extract.clade(tr, node = mrca)$tip.label
      if (!setequal(descendants, genus_tips)) {
        nonmono[[genus]] <- list(
          genus = genus, 
          genus_tips = sort(genus_tips), 
          mrca_descendants = sort(descendants), 
          contaminating_tips = sort(setdiff(descendants, genus_tips))
        )
      }
    }
  }
  
  # If any genus is non-monophyletic, don't collapse tree
  if (length(nonmono) > 0) {
    nonmono_df <- purrr::map_dfr(nonmono, \(x) {
      tibble(genus = x$genus, genus_tips = paste(x$genus_tips, collapse = "; "),
             mrca_descendants = paste(x$mrca_descendants, collapse = "; "),
             contaminating_tips = paste(x$contaminating_tips, collapse = "; ")
        )
      }
    )
    return(list(tree = NULL, nonmonophyletic = nonmono_df, missing_genus = character(0)))
  }
  
  # Keep one representative tip per genus
  representatives <- tr$tip.label[!duplicated(genus_map)]
  tr_collapsed <- keep.tip(tr, representatives)
  
  # Rename representative tips with genus names
  genus_names <- genus_map[match(tr_collapsed$tip.label, tr$tip.label)]
  tr_collapsed$tip.label <- genus_names
  
  list(tree = tr_collapsed, nonmonophyletic = NULL, missing_genus = character(0))
}

# Collapse an exclusive clade to a polytomy
collapse_clade_to_polytomy <- function(tr, target_tips) {
  if (!all(target_tips %in% tr$tip.label)) {return(tr)}

  mrca <- ape::getMRCA(tr, target_tips)
  descendants <- ape::extract.clade(tr, node = mrca)$tip.label
  if (!setequal(descendants, target_tips)) {return(tr)}

  ntip <- length(tr$tip.label)
  target_nodes <- match(target_tips, tr$tip.label)
  removed_nodes <- unique(unlist(lapply(target_nodes, \(tip) {
    node <- tip
    ancestors <- integer(0)
    while (node != mrca) {
      edge_index <- which(tr$edge[, 2] == node)
      node <- tr$edge[edge_index, 1]
      if (node != mrca && node > ntip) {ancestors <- c(ancestors, node)}
    }
    ancestors
  })))

  if (length(removed_nodes) == 0) {return(tr)}

  tip_path_lengths <- NULL
  if (!is.null(tr$edge.length)) {
    tip_path_lengths <- vapply(target_nodes, \(tip) {
      node <- tip
      path_edges <- integer(0)
      while (node != mrca) {
        edge_index <- which(tr$edge[, 2] == node)
        path_edges <- c(path_edges, edge_index)
        node <- tr$edge[edge_index, 1]
      }
      sum(tr$edge.length[path_edges])
    }, numeric(1))
  }

  keep_edges <- tr$edge[, 1] != mrca &
    !tr$edge[, 1] %in% removed_nodes &
    !tr$edge[, 2] %in% removed_nodes
  edge <- rbind(tr$edge[keep_edges, , drop = FALSE], cbind(mrca, target_nodes))

  internal_nodes <- sort(unique(edge[edge > ntip]))
  node_map <- setNames(seq.int(ntip + 1, length.out = length(internal_nodes)), internal_nodes)
  edge[edge > ntip] <- node_map[as.character(edge[edge > ntip])]

  tr$edge <- edge
  tr$Nnode <- length(internal_nodes)
  if (!is.null(tr$edge.length)) {
    tr$edge.length <- c(tr$edge.length[keep_edges], tip_path_lengths)
  }
  ape::reorder.phylo(tr)
}

# Create canonical tree
canonical_rooted_topology <- function(tr) {
  
  # Remove branch lengths
  tr$edge.length <- NULL
  
  # Ensure tree is rooted
  if (!is.rooted(tr)) {
    stop("Tree must be rooted before generating topology ID.")
  }
  
  # Recursive function returning a canonical string for each node
  recurse <- function(node) {
    
    # Tip
    if (node <= length(tr$tip.label)) {return(tr$tip.label[node])}
    
    # Descendant nodes
    children <- tr$edge[tr$edge[, 1] == node, 2]
    
    # Canonical representation of each child
    child_strings <- vapply(children, recurse, character(1))
    
    # Ignore arbitrary ordering of children
    child_strings <- sort(child_strings)
    
    paste0("(", paste(child_strings, collapse = ","), ")")
  }
  
  # Root node
  root_node <- setdiff(tr$edge[, 1], tr$edge[, 2])[1]
  
  recurse(root_node)
}

# Find MRCA nodes for requested clades
get_highlight_nodes <- function(tree, clades) {
  
  purrr::map2(clades, names(clades), \(tips, clade_name) {
      
      # Only use tips actually present in this tree
      tips_present <- intersect(tips, tree$tip.label)
      
      if (length(tips_present) == 0) {
        return(tibble(
          clade = clade_name,
          node = NA_integer_,
          tips_present = list(character(0))
        ))
      }
      
      # For a single tip, the "clade" is just that tip
      if (length(tips_present) == 1) {
        node <- match(tips_present, tree$tip.label)
      } else {
        node <- ape::getMRCA(tree, tips_present)
      }
      
      tibble(
        clade = clade_name,
        node = node,
        tips_present = list(tips_present)
      )
    }
  ) |>
    bind_rows()
}


################################ LOAD DATA #####################################

# Sample information
samples <- read_excel(file.path("data", "samples.xlsx"))

# Load trees
#   Loaded trees (tree_index$tree) are correct!
outgroups <- c("Umbelopsis nana GCA_054906655.1", "Umbelopsis ramanniana GCA_025399195.1", "Umbelopsis isabellina GCA_016758905.1")
tree_index <- discover_trees(dataset_options)
tree_index <- tree_index |>
  mutate(
    tree_label = paste(tree_id, tree_type, sep = "_"),
    tree = purrr::map(tree_file, \(f) {
      tr <- ape::read.tree(f)
      tr <- rename_tips(tr, samples)
      root_by_outgroup_mrca(tr, outgroups)}),
    n_tips = purrr::map_int(tree, \(x) length(x$tip.label)),
    rooted = purrr::map_lgl(tree, \(x) {!is.null(x) && ape::is.rooted(x)})
  )
write_csv(select(tree_index, -tree), file.path(data_dir, "tree_index.csv"))

# Checks
tree_index |> count(tree_type, rooted)
tree_index |> select(tree_id, tree_type, rooted, n_tips)
tree_index |> mutate(outgroup_monophyletic = purrr::map_lgl(tree, \(tr) {if (is.null(tr)) {FALSE} else {ape::is.monophyletic(tr, outgroups)}})) |>
  count(tree_type, outgroup_monophyletic)


############################# TREE SIMILARITY ##################################

# Create empty matrices
n_trees <- nrow(tree_index)
tree_ids <- tree_index$tree_label
rf_matrix <- matrix(0, nrow = n_trees, ncol = n_trees, dimnames = list(tree_ids, tree_ids))
msd_matrix <- matrix(0, nrow = n_trees, ncol = n_trees, dimnames = list(tree_ids, tree_ids))
shared_tips_matrix <- matrix(0, nrow = n_trees, ncol = n_trees, dimnames = list(tree_ids, tree_ids))

# Populate matrices
for (i in seq_len(n_trees)) {
  for (j in i:n_trees) {
    tips_shared <- length(intersect(tree_index$tree[[i]]$tip.label, tree_index$tree[[j]]$tip.label))
    rf_val <- rf_distance_pair(tree_index$tree[[i]], tree_index$tree[[j]], normalize = TRUE)
    rf_matrix[i, j] <- rf_val
    rf_matrix[j, i] <- rf_val
    msd_val <- ms_distance_pair(tree_index$tree[[i]], tree_index$tree[[j]])
    msd_matrix[i, j] <- msd_val
    msd_matrix[j, i] <- msd_val
    shared_tips_matrix[i, j] <- tips_shared
    shared_tips_matrix[j, i] <- tips_shared
  }
}
rf_long <- as.data.frame(as.table(rf_matrix)) %>%
  rename(tree_1 = Var1, tree_2 = Var2, rf_distance = Freq) %>%
  mutate(
    tree_1 = factor(tree_1, levels = tree_ids),
    tree_2 = factor(tree_2, levels = rev(tree_ids))
  )
msd_long <- as.data.frame(as.table(msd_matrix)) %>%
  rename(tree_1 = Var1, tree_2 = Var2, ms_distance = Freq) %>%
  mutate(
    tree_1 = factor(tree_1, levels = tree_ids),
    tree_2 = factor(tree_2, levels = rev(tree_ids))
  )

# Save output
write_csv(rf_long, file.path(data_dir, "rf_distance_long.csv"))
write.csv(rf_matrix, file.path(data_dir, "rf_distance_matrix.csv"), quote = FALSE)
write_csv(msd_long, file.path(data_dir, "ms_distance_long.csv"))
write.csv(msd_matrix, file.path(data_dir, "ms_distance_matrix.csv"), quote = FALSE)
write_csv(as.data.frame(as.table(shared_tips_matrix)), file.path(data_dir, "shared_tips_long.csv"))
write.csv(shared_tips_matrix, file.path(data_dir, "shared_tips_matrix.csv"), quote = FALSE)


############################### PLOT HEATMAP ###################################

# Robinson–Foulds (RF) heatmap
rf_heatmap <- ggplot(rf_long, aes(x = tree_1, y = tree_2, fill = rf_distance)) + 
  geom_tile(color = "white", linewidth = 0.25) + coord_equal() +
  scale_fill_viridis_c(option = "C", name = "RFD") +
  labs(title = "Robinson-Foulds Distance across \nBUSCO datasets and trimming methods", x = NULL, y = NULL) +
  theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), 
                                        axis.text = element_text(size = 14),
                                        panel.grid = element_blank())
ggsave(filename = file.path(figures_dir, "heatmap_pairwise_rfd.png"), plot = rf_heatmap,
  width = max(6, n_trees * 0.6), height = max(6, n_trees * 0.6), dpi = 300)

# Matching splits distance (MSD) heatmap
msd_heatmap <- ggplot(msd_long, aes(x = tree_1, y = tree_2, fill = ms_distance)) + 
  geom_tile(color = "white", linewidth = 0.25) + coord_equal() +
  scale_fill_viridis_c(option = "C", name = "MSD") +
  labs(title = "Matching Split Distance across \nBUSCO datasets and trimming methods", x = NULL, y = NULL) +
  theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), 
                                        axis.text = element_text(size = 14),
                                        panel.grid = element_blank())
ggsave(filename = file.path(figures_dir, "heatmap_pairwise_msd.png"), plot = msd_heatmap,
       width = max(6, n_trees * 0.6), height = max(6, n_trees * 0.6), dpi = 300)


########################## UNIQUE GENUS TREES ##################################

# Collapse species tree to genus
#   Genus trees (tree_index$tree) are correct!
tip_genus <- samples |> select(Tree_Formatted, Tax_Genus) |> filter(!is.na(Tree_Formatted), !is.na(Tax_Genus)) |> distinct()
collapse_results <- lapply(tree_index$tree, collapse_tree_by_genus, tip_genus = tip_genus)
trees_genus <- lapply(collapse_results, `[[`, "tree")
target_clade <- c("Mucor group A", "Mucor group B", "Parasitella")
trees_genus <- lapply(trees_genus, collapse_clade_to_polytomy, target_tips = target_clade)
tree_index <- tree_index |> mutate(genus_tree = trees_genus, genus_valid = !purrr::map_lgl(genus_tree, is.null))

# Get nonmonophyletic genera report
#   No nonmonophyletic genera
nonmono_report <- purrr::map2_dfr(collapse_results, seq_along(collapse_results), \(result, i) {
    if (is.null(result$nonmonophyletic)) {return(tibble())}
    result$nonmonophyletic |> mutate(tree_id = tree_index$tree_id[i], tree_type = tree_index$tree_type[i], tree_label = tree_index$tree_label[i], .before = 1)
  })
nonmono_report

# Checks
# Check that all loaded trees are rooted
tree_index |> mutate(rooted = purrr::map_lgl(tree, is.rooted)) |> count(tree_type, rooted)
# Check number of genera represented in each collapsed tree
#   44 genera
check_genera <- tree_index |> mutate(n_genera = purrr::map_int(genus_tree, \(tr) {if (is.null(tr)) NA_integer_ else length(tr$tip.label)})) |> select(tree_id, tree_type, genus_valid, n_genera) |> arrange(n_genera, tree_id)
# Check which genera are present in each valid collapsed tree
#   1 genus set
genus_sets <- tree_index |> mutate(genus_set = purrr::map(genus_tree, \(tr) {if (is.null(tr)) character(0) else sort(tr$tip.label)}))
genus_sets |> summarise(n_unique_genus_sets = n_distinct(paste(purrr::map_chr(genus_set, paste, collapse = "|"))))
genus_sets |> mutate(genus_set_id = purrr::map_chr(genus_set, paste, collapse = "|")) |> count(genus_set_id, sort = TRUE)

# Generate topology ID for every tree
tree_index <- tree_index |> mutate(topology_id = purrr::map_chr(genus_tree, \(tr) {
    if (is.null(tr)) {NA_character_} else {canonical_rooted_topology(tr)}}))
topology_lookup <- tree_index |> filter(!is.na(topology_id)) |> 
  count(topology_id, name = "n_trees") |> arrange(desc(n_trees), topology_id) |>
  mutate(
    topology = paste0("T", sprintf("%02d", row_number())),
    proportion = n_trees / sum(n_trees)
  )
tree_topology <- tree_index |>
  left_join(topology_lookup, by = "topology_id") |>
  select(tree_id, tree_type, n_tips, genus_valid, topology, topology_id)
write_csv(tree_topology, file.path(data_dir, "topology_assignment.csv"))

# Summary
topology_summary <- tree_topology |> filter(!is.na(topology)) |> group_by(topology) |>
  summarise(
    n_trees = n(),
    n_concat = sum(tree_type == "concat"),
    n_astral = sum(tree_type == "astral"),
    datasets = paste(paste(tree_id, tree_type, sep = "_"), collapse = ", "), .groups = "drop") |>
  arrange(desc(n_trees), topology)
write.csv(topology_summary, file.path(data_dir, "topology_summary.csv"))

# Extract one representative tree for every unique topology
#   Make sure to match by tree_id and tree_type!!
representative <- tree_topology |> arrange(topology) |> group_by(topology) |> slice(1) |> ungroup()
representative <- representative |> left_join(tree_index |> select(tree_id, tree_type, genus_tree), by = c("tree_id", "tree_type"))
representative <- representative |> left_join(topology_summary |> select(topology, datasets), by = c("topology"))
unique_genus_trees <- representative$genus_tree
class(unique_genus_trees) <- "multiPhylo"
length(unique_genus_trees)

# Rotate nodes for T02, T04, and T05 for comparable displays across trees
rotate_taxa <- c(
  "Benjaminiella",
  "Cokeromyces",
  "Mycotypha",
  "Mucor group D",
  "Blakeslea",
  "Choanephora",
  "Gilbertella",
  "Mucor group A",
  "Mucor group B",
  "Parasitella",
  "Mucor group C",
  "Actinomucor"
)

# Define clades to highlight
highlight_clades <- list(
  "Mycotypha" = "Mycotypha",
  "Radiomyces" = "Radiomyces",
  "Parasitella + Mucor A + Mucor B" = c(
    "Parasitella",
    "Mucor group A",
    "Mucor group B"
  )
)
highlight_colors <- c(
  "Mycotypha" = "#756BB1",
  "Radiomyces" = "#2CA25F",
  "Parasitella + Mucor A + Mucor B" = "#E6550D"
)

# Plot all unique trees
plots <- list()
for (i in seq_along(unique_genus_trees)) {
  tree <- unique_genus_trees[[i]]
  # Format dataset list
  dataset_text <- paste(strwrap(representative$datasets[i], width = 70), collapse = "\n")
  p <- ggtree(tree) + 
    labs(title = representative$topology[i], subtitle = paste0("Datasets: ", dataset_text)) +
    geom_tiplab(size = 3, fontface = "italic") + 
    xlim_tree(3) + 
    theme_tree() 
  # Flip certain trees branches
  if (length(threshold_options) < 7) {
    if (representative$topology[i] %in% c("T02", "T03")) {
      rotate_tips <- intersect(rotate_taxa, tree$tip.label)
      if (length(rotate_tips) >= 2) {
        rotate_node <- ape::getMRCA(tree, rotate_tips)
        p <- rotate(p, rotate_node)
        # Get the two descendant nodes of the rotated node to rotate to return to correct order
        children <- tree$edge[tree$edge[, 1] == rotate_node, 2]
        # Flip BOTH descendant clades
        if (length(children) == 2) {
          p <- rotate(p, children[1])
          p <- rotate(p, children[2])
        }
      }
    }
  }
  # Find the appropriate nodes in THIS tree
  highlight_nodes <- get_highlight_nodes(tree, highlight_clades)
  for (j in seq_len(nrow(highlight_nodes))) {
    node <- highlight_nodes$node[j]
    if (!is.na(node)) {
      p <- p + geom_hilight(node = node, fill = highlight_colors[highlight_nodes$clade[j]], alpha = 0.7)
    }
  }
  plots[[i]] <- p
}

# Save plots
if (length(threshold_options) < 7) {
  plots_ordered <- plots[c(
    which(representative$topology == "T01"),
    which(representative$topology == "T02"),
    which(representative$topology == "T05"),
    which(representative$topology == "T04"),
    which(representative$topology == "T03")
  )]
  combined_plot <- wrap_plots(plots_ordered, ncol = 3)
  plot_width <- 24
  plot_height <- 16
  filename <- "unique_genus_trees_subset.pdf"
} else {
  combined_plot <- wrap_plots(plots, ncol = 4)
  plot_width <- 24
  plot_height <- 24
  filename <- "unique_genus_trees_full.pdf"
}
ggsave(file.path(figures_dir, filename), combined_plot, width = plot_width, height = plot_height)

# In summary:
#   Two axes of species tree variation: concat vs. coalescence and clipkit vs. trimal
#   Trimal has Radiomyces in a different position (plus Mucor and Parasitella) compared to ClipKIT
#   Coalescence has Mycotypha in a different position compared to concat
#   Concat ClipKIT33 differs from the other concat ClipKIT trees by in the topology of Mucor group B, Mucor group A, and Parasitella, which is shared by the trimal astral trees
