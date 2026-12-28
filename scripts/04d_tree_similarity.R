############################## LOAD LIBRARIES ##################################

library(ape)
library(extrafont)
library(ggtree)
library(patchwork)
library(phangorn)
library(phytools)
library(readxl)
library(tidyverse)
library(TreeDist)
library(vegan)


################################# CONFIG #######################################

trim_options <- c("clipkit", "clipkit2", "trimal")
threshold_options <- c("33", "75", "90", "95", "98", "99", "100")
dataset_df <- expand.grid(trim_options, threshold_options)
dataset_options <- paste(dataset_df$Var1, dataset_df$Var2, sep = "-")
dataset_options <- dataset_options[order(dataset_df$Var1, as.numeric(dataset_df$Var2))]
data_dir <- file.path("data", "tree_variation")
figures_dir <- file.path("figs", "tree_variation")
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
  
  # Find MRCA of the outgroup taxa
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

# Format and check matrix validity
format_matrix <- function(mat) {
  mat <- as.matrix(mat)
  storage.mode(mat) <- "numeric"
  if (nrow(mat) != ncol(mat)) {
    stop(sprintf("Matrix is not square (%d rows x %d cols).", nrow(mat), ncol(mat)))
  } else if (!isSymmetric(mat)) {
    stop("Matrix is not symmetrical")
  } else if (!all(diag(mat) == 0)) {
    stop("Matrix diagonals not equal to 0")
  } else if (any(is.na(mat))) {
    stop("NA values in matrix")
  }
  mat
}

# Ordination
mds_ordination <- function(mat, correction = NULL, outfile = NULL, width = 10, height = 10) {
  
  # Make sure matrix is in good order
  mat <- format_matrix(mat)
  
  # Check correction
  if (!is.null(correction) && !correction %in% c("lingoes", "cailliez")) {
    stop("Correction must be NULL, 'lingoes', or 'cailliez'")
  }
  
  # Run PCoA
  #   If correction is NULL then no correction
  ord <- wcmdscale(as.dist(mat), eig = TRUE, add = correction)
  
  # Plot
  #   Color points by mean distance from all other points (trees)
  pcoa_df <- data.frame(tree = rownames(mat), PCo1 = ord$points[, 1],  PCo2 = ord$points[, 2])
  positive_eig <- ord$eig > 0
  var_exp <- 100 * ord$eig / sum(ord$eig[positive_eig])
  p <- ggplot(pcoa_df, aes(PCo1, PCo2)) + geom_point(size = 2) + theme_minimal() +
    labs(x = sprintf("PCo1 (%.1f%%)", var_exp[1]), y = sprintf("PCo2 (%.1f%%)", var_exp[2]))
  if (!is.null(outfile)) ggsave(outfile, p, height = height, width = width)
  
  # Return ordination list
  list(ordination = ord, plot = p)
}
nmds_ordination <- function(mat, tree_index, outfile = NULL, width = 10, height = 10) {
  
  # Make sure matrix is in good order
  mat <- format_matrix(mat)
  
  # Run NMDS
  ord <- metaMDS(as.dist(mat), try = 100, trymax = 500)
  
  # Extract site scores and metadata
  scores_df <- as.data.frame(ord$points) |>
    dplyr::rename(NMDS1 = MDS1, NMDS2 = MDS2) |>
    tibble::rownames_to_column("tree_label") |>
    dplyr::left_join(
      tree_index |>
        dplyr::mutate(
          busco_threshold = sub(".*-", "", tree_id),
          trim_method = sub("-[0-9]+$", "", tree_id),
          tree_type = dplyr::recode(tree_type, astral = "coalescence", concat = "concatenation")
        ) |>
        dplyr::select(tree_label, busco_threshold, trim_method, tree_type),
      by = "tree_label"
    )
  
  threshold_levels <- levels(factor(scores_df$busco_threshold))
  threshold_colors <- setNames(scales::hue_pal()(length(threshold_levels)), threshold_levels)
  threshold_breaks <- c(setdiff(threshold_levels, "100"), intersect("100", threshold_levels))
  fill_colors <- c(
    coalescence = "white",
    setNames(unname(threshold_colors), paste0("concatenation_", names(threshold_colors)))
  )
  scores_df <- scores_df |>
    dplyr::mutate(
      point_fill = dplyr::if_else(
        tree_type == "coalescence",
        "coalescence",
        paste0("concatenation_", busco_threshold)
      )
    )
  
  # Plot
  p <- ggplot(scores_df, aes(NMDS1, NMDS2, color = factor(busco_threshold), shape = trim_method, fill = point_fill)) +
    stat_ellipse(
      data = scores_df,
      aes(NMDS1, NMDS2, group = tree_type, linetype = tree_type),
      inherit.aes = FALSE,
      color = "grey30",
      level = 0.95,
      linewidth = 0.8,
      show.legend = FALSE
    ) +
    geom_point(size = 4, stroke = 1, alpha = 0.75) +
    theme_minimal() +
    scale_shape_manual(
      values = c(clipkit = 21, clipkit2 = 22, trimal = 24), 
      labels = c(clipkit = "ClipKIT \"gappy\"", clipkit2 = "ClipKIT \"kpi\"", trimal = "TrimAl")
      ) +
    scale_linetype_manual(values = c(coalescence = "dashed", concatenation = "solid"), guide = "none") +
    scale_color_manual(values = threshold_colors, breaks = threshold_breaks) +
    scale_fill_manual(
        values = fill_colors,
        breaks = c("coalescence", paste0("concatenation_", threshold_levels[1])),
        labels = c("Coalescence", "Concatenation")
      ) +
    guides(
      color = guide_legend(title = "BUSCO threshold (%)", override.aes = list(fill = "white", alpha = 1)),
      shape = guide_legend(title = "Trimming method", override.aes = list(fill = "white", alpha = 1, color = "grey30")),
      fill = guide_legend(title = "Phylogenomic analysis", override.aes = list(fill = c("white", "grey30"), color = "grey30", shape = 21))
      ) +
    labs(x = "NMDS1", y = "NMDS2", subtitle = paste0("Stress = ", round(ord$stress, 3))) +
    theme(
      text = element_text(size = 16),
      axis.title = element_text(size = 18),
      axis.text = element_text(size = 15),
      plot.subtitle = element_text(size = 15),
      legend.title = element_text(size = 16),
      legend.text = element_text(size = 14)
      )
  if (!is.null(outfile)) ggsave(outfile, p, height = height, width = width)
  
  # Return ordination list
  list(ordination = ord, scores = scores_df, plot = p)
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
  ) |> bind_rows()
}

# Find MAST (maximum agreement subtree)
base_is_clade <- function(tree, tips) {
  if (!all(tips %in% tree$tip.label)) return(FALSE)
  mrca <- ape::getMRCA(tree, tips)
  !is.null(mrca) && !is.na(mrca) && setequal(ape::extract.clade(tree, node = mrca)$tip.label, tips)
}
base_progressive_mast <- function(start) {
  n_trees <- length(genus_trees)
  order <- c(start:n_trees, if (start > 1L) seq_len(start - 1L))
  agreement <- genus_trees[[order[1]]]
  for (i in order[-1]) {
    agreement <- phangorn::mast(agreement, genus_trees[[i]], rooted = TRUE)
  }
  agreement
}
base_candidate_clades <- function(tree) {
  children <- split(tree$edge[, 2], tree$edge[, 1])
  root <- setdiff(tree$edge[, 1], tree$edge[, 2])[1]
  clades <- lapply(names(children), \(node) {
    if (as.integer(node) == root) return(NULL)
    tips <- ape::extract.clade(tree, node = as.integer(node))$tip.label
    if (length(tips) < 2L) return(NULL)
    tips
  })
  Filter(Negate(is.null), clades)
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
tree_index |> mutate(outgroup_monophyletic = purrr::map_lgl(tree, \(tr) {
  if (is.null(tr)) {FALSE} else {ape::is.monophyletic(tr, outgroups)}
  })) |> count(tree_type, outgroup_monophyletic)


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
rf_long <- as.data.frame(as.table(rf_matrix)) |>
  rename(tree_1 = Var1, tree_2 = Var2, rf_distance = Freq) |>
  mutate(
    tree_1 = factor(tree_1, levels = tree_ids),
    tree_2 = factor(tree_2, levels = rev(tree_ids))
  )
msd_long <- as.data.frame(as.table(msd_matrix)) |>
  rename(tree_1 = Var1, tree_2 = Var2, ms_distance = Freq) |>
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

theme_heatmap <- theme_minimal() + theme(
  axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
  axis.text = element_text(size = 24),
  panel.grid = element_blank()
)

# Robinson–Foulds (RF) heatmap
rf_heatmap <- ggplot(rf_long, aes(x = tree_1, y = tree_2, fill = rf_distance)) + 
  geom_tile(color = "white", linewidth = 0.25) + coord_equal() +
  scale_fill_viridis_c(option = "C", name = "RFD") +
  labs(title = NULL, x = NULL, y = NULL) +
  theme_heatmap
ggsave(filename = file.path(figures_dir, "heatmap_pairwise_rfd.png"), plot = rf_heatmap,
  width = max(6, n_trees * 0.6), height = max(6, n_trees * 0.6), dpi = 300)

# Matching splits distance (MSD) heatmap
msd_heatmap <- ggplot(msd_long, aes(x = tree_1, y = tree_2, fill = ms_distance)) + 
  geom_tile(color = "white", linewidth = 0.25) + coord_equal() +
  scale_fill_viridis_c(option = "C", name = "MSD") +
  labs(title = NULL, x = NULL, y = NULL) +
  theme_heatmap
ggsave(filename = file.path(figures_dir, "heatmap_pairwise_msd.png"), plot = msd_heatmap,
       width = max(6, n_trees * 0.6), height = max(6, n_trees * 0.6), dpi = 300)


######################### MULTIDIMENSIONAL PLOTTING ############################

# Information on PCA, PCoA, and NMDS:
#   https://www.cd-genomics.com/blog/pca-pcoa-nmds-differences-applications/

# Principal Coordinate Analysis (PCoA) is the exact same thing as Metric Multidimensional Scaling (MDS). 
# Principal Component Analysis (PCA) is a closely related technique that qualifies as a special case of MDS, 
# but it operates directly on a feature matrix rather than a pre-computed distance matrix.

# PCoA starts from a different premise [than PCA]. Instead of summarizing 
# variance across original variables, it starts with a matrix of pairwise 
# distances among samples. The core question is no longer “Which directions 
# explain variance?” It becomes “How can these sample-to-sample dissimilarities 
# be represented in a Euclidean coordinate system?” That shift sounds subtle, 
# but it changes the biological meaning of the ordination from the ground up.

# PCoA ----

# If there are a substantial number of large negative values, then nonEuclidian and need to correct
#   One of the most important strengths of PCoA is also one of the most misunderstood. 
#   If the chosen distance matrix is not strictly Euclidean, the eigendecomposition 
#   can produce negative eigenvalues. This is not just a technical nuisance. It 
#   is a signal that the distance relationships cannot be represented perfectly 
#   in ordinary Euclidean space.

# MSD
#   The PCoA is telling me that MSD space is not well approximated by a Euclidean space!
#   If the correlation is very high (e.g., >0.95), the choice of correction does not matter much.
result_msd_pcoa <- mds_ordination(msd_matrix, outfile = file.path(figures_dir, "pcoa_msd.pdf"))
eig <- result_msd_pcoa$ordination$eig
sum(abs(eig[eig < 0])) / sum(abs(eig)) # fraction of total eigenvalue magnitude that is negative
eig[eig < 0]
result_msd_lin <- mds_ordination(msd_matrix, outfile = file.path(figures_dir, "pcoa_msd_lingoes.pdf"), correction = "lingoes")
result_msd_cal <- mds_ordination(msd_matrix, outfile = file.path(figures_dir, "pcoa_msd_cailliez.pdf"), correction = "cailliez")
protest(result_msd_lin$ordination$points[,1:2], result_msd_cal$ordination$points[,1:2], permutations = 999)

# Robinson-Foulds
result_rf_pcoa <- mds_ordination(rf_matrix, outfile = file.path(figures_dir, "pcoa_rfd.pdf"))
eig <- result_rf_pcoa$ordination$eig
sum(abs(eig[eig < 0])) / sum(abs(eig)) # fraction of total eigenvalue magnitude that is negative
eig[eig < 0]
result_rf_lin <- mds_ordination(rf_matrix, outfile = file.path(figures_dir, "pcoa_rfd_lingoes.pdf"), correction = "lingoes")
result_rf_cal <- mds_ordination(rf_matrix, outfile = file.path(figures_dir, "pcoa_rfd_cailliez.pdf"), correction = "cailliez")
protest(result_rf_lin$ordination$points[,1:2], result_rf_cal$ordination$points[,1:2], permutations = 999)

# NMDS ----

# NMDS is focused on rank order
#   Lower stress means the two-dimensional or three-dimensional map is doing a 
#   better job of respecting the original ordering of sample relationships  
#   Unlike PCA, which offers explained variance, or PCoA, which offers eigenvalue-based summaries, 
#   NMDS asks the analyst to look directly at goodness of fit (called stress) .
result_msd_nmds <- nmds_ordination(msd_matrix, tree_index, outfile = file.path(figures_dir, "nmds_msd.pdf"), height = 8, width = 12)
result_rf_nmds <- nmds_ordination(rf_matrix, tree_index, outfile = file.path(figures_dir, "nmds_rfd.pdf"), height = 8, width = 12)

# Quick Guidelines for Stress Values
#   < 0.05: Excellent representation with minimal distortion.
#   < 0.10: Great representation.
#   < 0.20: Good and acceptable for interpretation.
#   > 0.30: Poor representation; the plot is unreliable.

# Correlations ----

# NMDS has high correlation, better 2D representation of the data. 
# Report stress and correlation with original distance matrix.
original_matrices <- list(
  MSD = msd_matrix,
  RF = rf_matrix
)
ordinations <- list(
  MSD_PCoA = result_msd_pcoa,
  MSD_Lingoes = result_msd_lin,
  MSD_Cailliez = result_msd_cal,
  MSD_NMDS = result_msd_nmds,
  RF_PCoA = result_rf_pcoa,
  RF_Lingoes = result_rf_lin,
  RF_Cailliez = result_rf_cal,
  RF_NMDS = result_rf_nmds
)
ordination_correlations <- purrr::imap_dfr(ordinations, function(x, name) {
  original <- if (grepl("^MSD", name)) msd_matrix else rf_matrix
  original_dist <- as.vector(as.dist(original))
  ordination_dist <- as.vector(dist(x$ordination$points[, 1:2]))
  tibble::tibble(
    ordination = name,
    pearson = cor(original_dist, ordination_dist, method = "pearson"),
    spearman = cor(original_dist, ordination_dist, method = "spearman")
  )
})
ordination_correlations


########################## UNIQUE GENUS TREES ##################################

# Now that I have characterized tree distances, let's actually explore the various trees.

# A maximum agreement subtree (MAST) removes conflicting species (taxa) to keep a completely resolved, unambiguous tree structure, 
# whereas a consensus tree keeps all species and collapses conflicting branches into polytomies (unresolved nodes).

# Prep ----

# Exclude 100% BUSCO-threshold trees from the unique genus-tree analysis given that they were so different. 
tree_index_filtered <- tree_index |> dplyr::filter(sub(".*-", "", tree_id) != "100")

# Collapse species tree to genus
#   Lookup table (tip label and corresponding genus)
tip_genus_lookup <- samples |> select(Tree_Formatted, Tax_Genus) |> filter(!is.na(Tree_Formatted), !is.na(Tax_Genus)) |> distinct()
#   Collapse trees
collapsed_results <- lapply(tree_index_filtered$tree, collapse_tree_by_genus, tip_genus = tip_genus_lookup)
#   Extract the collapsed genus trees
genus_trees <- lapply(collapsed_results, `[[`, "tree")
genus_trees_labels <- tree_index_filtered$tree_label
tree_index_filtered <- tree_index_filtered |> 
  mutate(genus_tree = genus_trees, genus_valid = !purrr::map_lgl(genus_tree, is.null))

# Validate genus trees
failed_base_trees <- which(vapply(collapsed_results, \(result) is.null(result$tree), logical(1)))
if (length(failed_base_trees) > 0) {
  stop(
    "Could not collapse genera for base-tree input(s): ",
    paste(tree_index_filtered$tree_label[failed_base_trees], collapse = ", ")
  )
}
if (length(genus_trees) < 2) {
  stop("At least two trees are required to find a common base tree.")
}
all_tips <- genus_trees[[1]]$tip.label
if (!all(vapply(genus_trees, \(tree) setequal(tree$tip.label, all_tips), logical(1)))) {
  stop("Base-tree input trees must have matching genus tip sets.")
}
if (!all(vapply(genus_trees, ape::is.rooted, logical(1)))) {
  stop("All base-tree input trees must be rooted.")
}

# Unique genues trees ----

# Generate topology ID for every tree
tree_index_filtered <- tree_index_filtered |> mutate(topology_id = purrr::map_chr(genus_tree, \(tr) {
    if (is.null(tr)) {NA_character_} else {canonical_rooted_topology(tr)}}))
topology_lookup <- tree_index_filtered |> filter(!is.na(topology_id)) |> 
  count(topology_id, name = "n_trees") |> arrange(desc(n_trees), topology_id) |>
  mutate(
    topology = paste0("T", sprintf("%02d", row_number())),
    proportion = n_trees / sum(n_trees)
  )
tree_topology <- tree_index_filtered |>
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
representative <- representative |> left_join(tree_index_filtered |> select(tree_id, tree_type, genus_tree), by = c("tree_id", "tree_type"))
representative <- representative |> left_join(topology_summary |> select(topology, datasets), by = c("topology"))
unique_genus_trees <- representative$genus_tree
class(unique_genus_trees) <- "multiPhylo"
length(unique_genus_trees)

# Plot all unique trees
#   16 unique genus-collapsed trees
#   11 when BUSCO 100 trees are excluded
plots <- list()
for (i in seq_along(unique_genus_trees)) {
  tree <- unique_genus_trees[[i]]
  # Format dataset list
  dataset_text <- paste(strwrap(representative$datasets[i], width = 70), collapse = "\n")
  p <- ggtree(tree) + labs(title = representative$topology[i], subtitle = paste0("Datasets: ", dataset_text)) +
    geom_tiplab(size = 4, fontface = "italic") + xlim_tree(3) + theme_tree() 
  plots[[i]] <- p
}

# Save plot and trees
combined_plot <- wrap_plots(plots, ncol = 4)
ggsave(file.path(figures_dir, "unique_genus_trees.pdf"), combined_plot, width = 24, height = 24)

# Maximum agreement subtree (automatic) ----

# Find MAST candidates
base_mast_candidates <- lapply(seq_along(genus_trees), base_progressive_mast)

# Identify unique rooted topologies
base_candidate_signatures <- vapply(base_mast_candidates, canonical_rooted_topology, character(1))
base_mast_candidates <- base_mast_candidates[!duplicated(base_candidate_signatures)]
base_candidate_signatures <- base_candidate_signatures[!duplicated(base_candidate_signatures)]

# Retain candidates with the maximum number of tips
#   2 candidates, one with the most tips (35 v 34)
base_mast_sizes <- vapply(base_mast_candidates, \(tree) length(tree$tip.label), integer(1))
base_mast_candidates <- base_mast_candidates[base_mast_sizes == max(base_mast_sizes)]
base_candidate_signatures <- base_candidate_signatures[base_mast_sizes == max(base_mast_sizes)]

# Break equal-size ties using clade support
#   Not relevant for this case
base_candidate_support <- vapply(base_mast_candidates, \(tree) {
  clades <- base_candidate_clades(tree)
  if (length(clades) == 0L) return(0)
  sum(vapply(clades, \(tips) {
    sum(vapply(genus_trees, base_is_clade, logical(1), tips = tips))
  }, numeric(1)))
}, numeric(1))

# Rank by clade support, then canonical topology
base_candidate_order <- order(-base_candidate_support, base_candidate_signatures)
base_agreement_tree <- base_mast_candidates[[base_candidate_order[1]]]

# Excluded tips (variably positioned genera)
base_excluded_tips <- sort(setdiff(all_tips, base_agreement_tree$tip.label))
write_csv(tibble(tip = base_excluded_tips), file.path(data_dir, "base_consensus_excluded_tips.csv"))

# Validate shared MAST
base_consensus_inputs <- lapply(genus_trees, \(tree) {keep.tip(tree, base_agreement_tree$tip.label)})
names(base_consensus_inputs) <- genus_trees_labels
base_projected_topologies <- vapply(base_consensus_inputs, canonical_rooted_topology, character(1))
if (length(unique(base_projected_topologies)) != 1L) {
  stop("The selected maximum-agreement subtree is not shared by every input tree.")
}
base_consensus_tree <- ape::consensus(base_consensus_inputs, p = 1, check.labels = TRUE, rooted = TRUE)
if (!identical(canonical_rooted_topology(base_consensus_tree), base_projected_topologies[[1]])) {
  stop("The strict consensus differs from the selected maximum-agreement subtree.")
}
saveRDS(base_consensus_tree, file.path(data_dir, "base_consensus_tree_cladogram.rds"))
ape::write.tree(base_consensus_tree, file.path(data_dir, "base_consensus_tree_cladogram.nwk"))
message(
  "Base consensus from ", length(base_consensus_inputs), " trees retains ",
  length(base_agreement_tree$tip.label), " genera and excludes ", length(base_excluded_tips),
  " unstable genera."
)

# The MAST identifies the maximum shared taxon subset, 
# whereas the strict consensus verifies and represents the shared 
# phylogenetic relationships within that subset.

# Plot MAST
mast_tree <- ggtree(base_agreement_tree) + 
  geom_tiplab(size = 6, fontface = "italic") + xlim_tree(2) + theme_tree()
ggsave(file.path(figures_dir, "mast.pdf"), mast_tree, width = 12, height = 16)

# Maximum agreement subtree (manual) - original approach ----

# Some variation is due to differences in branching order of the clade including 
#   Mucor group A, Mucor group B, and Parasitella
# Let's collapse it into a polytomy and see how many trees then... 
#   This removes 4 unique trees (7 total unique after collapsing Mucor group A, Mucor group B, and Parasitella into a polytomy)
target_clade <- c("Mucor group A", "Mucor group B", "Parasitella")
genus_trees_poly <- lapply(genus_trees, collapse_clade_to_polytomy, target_tips = target_clade)
tree_index_filtered_poly <- tree_index_filtered |> mutate(genus_tree = genus_trees_poly, genus_valid = !purrr::map_lgl(genus_tree, is.null))
tree_index_filtered_poly <- tree_index_filtered_poly |> mutate(topology_id = purrr::map_chr(genus_tree, \(tr) {
  if (is.null(tr)) {NA_character_} else {canonical_rooted_topology(tr)}}))
topology_lookup <- tree_index_filtered_poly |> filter(!is.na(topology_id)) |> 
  count(topology_id, name = "n_trees") |> arrange(desc(n_trees), topology_id) |>
  mutate(
    topology = paste0("T", sprintf("%02d", row_number())),
    proportion = n_trees / sum(n_trees)
  )
tree_topology <- tree_index_filtered_poly |>
  left_join(topology_lookup, by = "topology_id") |>
  select(tree_id, tree_type, n_tips, genus_valid, topology, topology_id)
#write_csv(tree_topology, file.path(data_dir, "topology_assignment_collapsed_Mucor-Parasitella.csv"))
topology_summary <- tree_topology |> filter(!is.na(topology)) |> group_by(topology) |>
  summarise(
    n_trees = n(),
    n_concat = sum(tree_type == "concat"),
    n_astral = sum(tree_type == "astral"),
    datasets = paste(paste(tree_id, tree_type, sep = "_"), collapse = ", "), .groups = "drop") |>
  arrange(desc(n_trees), topology)
#write.csv(topology_summary, file.path(data_dir, "topology_summary_collapsed_Mucor-Parasitella.csv"))
representative <- tree_topology |> arrange(topology) |> group_by(topology) |> slice(1) |> ungroup()
representative <- representative |> left_join(tree_index_filtered_poly |> select(tree_id, tree_type, genus_tree), by = c("tree_id", "tree_type"))
representative <- representative |> left_join(topology_summary |> select(topology, datasets), by = c("topology"))
unique_genus_trees <- representative$genus_tree
class(unique_genus_trees) <- "multiPhylo"
length(unique_genus_trees)
plots <- list()
for (i in seq_along(unique_genus_trees)) {
  tree <- unique_genus_trees[[i]]
  dataset_text <- paste(strwrap(representative$datasets[i], width = 70), collapse = "\n")
  p <- ggtree(tree) + labs(title = representative$topology[i], subtitle = paste0("Datasets: ", dataset_text)) +
    geom_tiplab(size = 4, fontface = "italic") + xlim_tree(3) + theme_tree() 
  plots[[i]] <- p
}
combined_plot <- wrap_plots(plots, ncol = 3)
ggsave(file.path(figures_dir, "unique_genus_trees_collapsed_Mucor-Parasitella.pdf"), combined_plot, width = 24, height = 24)

# If I remove Radiomyces, how many unique genus trees are there then?
#   Four! 
genus_trees_poly_radio <- lapply(genus_trees_poly, ape::drop.tip, tip = "Radiomyces")
tree_index_filtered_poly_radio <- tree_index_filtered_poly |> mutate(genus_tree = genus_trees_poly_radio, genus_valid = !purrr::map_lgl(genus_tree, is.null))
tree_index_filtered_poly_radio <- tree_index_filtered_poly_radio |> mutate(topology_id = purrr::map_chr(genus_tree, \(tr) {
  if (is.null(tr)) {NA_character_} else {canonical_rooted_topology(tr)}}))
topology_lookup <- tree_index_filtered_poly_radio |> filter(!is.na(topology_id)) |> 
  count(topology_id, name = "n_trees") |> arrange(desc(n_trees), topology_id) |>
  mutate(
    topology = paste0("T", sprintf("%02d", row_number())),
    proportion = n_trees / sum(n_trees)
  )
tree_topology <- tree_index_filtered_poly_radio |>
  left_join(topology_lookup, by = "topology_id") |>
  select(tree_id, tree_type, n_tips, genus_valid, topology, topology_id)
#write_csv(tree_topology, file.path(data_dir, "topology_assignment_collapsed_Mucor-Parasitella_removed_Radiomyces.csv"))
topology_summary <- tree_topology |> filter(!is.na(topology)) |> group_by(topology) |>
  summarise(
    n_trees = n(),
    n_concat = sum(tree_type == "concat"),
    n_astral = sum(tree_type == "astral"),
    datasets = paste(paste(tree_id, tree_type, sep = "_"), collapse = ", "), .groups = "drop") |>
  arrange(desc(n_trees), topology)
#write.csv(topology_summary, file.path(data_dir, "topology_summary_collapsed_Mucor-Parasitella_removed_Radiomyces.csv"))
representative <- tree_topology |> arrange(topology) |> group_by(topology) |> slice(1) |> ungroup()
representative <- representative |> left_join(tree_index_filtered_poly_radio |> select(tree_id, tree_type, genus_tree), by = c("tree_id", "tree_type"))
representative <- representative |> left_join(topology_summary |> select(topology, datasets), by = c("topology"))
unique_genus_trees <- representative$genus_tree
class(unique_genus_trees) <- "multiPhylo"
length(unique_genus_trees)
plots <- list()
for (i in seq_along(unique_genus_trees)) {
  tree <- unique_genus_trees[[i]]
  dataset_text <- paste(strwrap(representative$datasets[i], width = 70), collapse = "\n")
  p <- ggtree(tree) + labs(title = representative$topology[i], subtitle = paste0("Datasets: ", dataset_text)) +
    geom_tiplab(size = 4, fontface = "italic") + xlim_tree(3) + theme_tree() 
  plots[[i]] <- p
}
combined_plot <- wrap_plots(plots, ncol = 2)
ggsave(file.path(figures_dir, "unique_genus_trees_collapsed_Mucor-Parasitella_removed_Radiomyces.pdf"), combined_plot, width = 24, height = 24)

# And how about Mycotypha? 
#   No change, still 4 unique genus-level trees 
genus_trees_poly_radio_myco <- lapply(genus_trees_poly_radio, ape::drop.tip, tip = "Mycotypha")
tree_index_filtered_poly_radio_myco <- tree_index_filtered_poly_radio |> mutate(genus_tree = genus_trees_poly_radio_myco, genus_valid = !purrr::map_lgl(genus_tree, is.null))
tree_index_filtered_poly_radio_myco <- tree_index_filtered_poly_radio_myco |> mutate(topology_id = purrr::map_chr(genus_tree, \(tr) {
  if (is.null(tr)) {NA_character_} else {canonical_rooted_topology(tr)}}))
topology_lookup <- tree_index_filtered_poly_radio_myco |> filter(!is.na(topology_id)) |> 
  count(topology_id, name = "n_trees") |> arrange(desc(n_trees), topology_id) |>
  mutate(
    topology = paste0("T", sprintf("%02d", row_number())),
    proportion = n_trees / sum(n_trees)
  )
tree_topology <- tree_index_filtered_poly_radio_myco |>
  left_join(topology_lookup, by = "topology_id") |>
  select(tree_id, tree_type, n_tips, genus_valid, topology, topology_id)
#write_csv(tree_topology, file.path(data_dir, "topology_assignment_collapsed_Mucor-Parasitella_removed_Radiomyces_Mycotypha.csv"))
topology_summary <- tree_topology |> filter(!is.na(topology)) |> group_by(topology) |>
  summarise(
    n_trees = n(),
    n_concat = sum(tree_type == "concat"),
    n_astral = sum(tree_type == "astral"),
    datasets = paste(paste(tree_id, tree_type, sep = "_"), collapse = ", "), .groups = "drop") |>
  arrange(desc(n_trees), topology)
#write.csv(topology_summary, file.path(data_dir, "topology_summary_collapsed_Mucor-Parasitella_removed_Radiomyces_Mycotypha.csv"))
representative <- tree_topology |> arrange(topology) |> group_by(topology) |> slice(1) |> ungroup()
representative <- representative |> left_join(tree_index_filtered_poly_radio_myco |> select(tree_id, tree_type, genus_tree), by = c("tree_id", "tree_type"))
representative <- representative |> left_join(topology_summary |> select(topology, datasets), by = c("topology"))
unique_genus_trees <- representative$genus_tree
class(unique_genus_trees) <- "multiPhylo"
length(unique_genus_trees)
plots <- list()
for (i in seq_along(unique_genus_trees)) {
  tree <- unique_genus_trees[[i]]
  dataset_text <- paste(strwrap(representative$datasets[i], width = 70), collapse = "\n")
  p <- ggtree(tree) + labs(title = representative$topology[i], subtitle = paste0("Datasets: ", dataset_text)) +
    geom_tiplab(size = 4, fontface = "italic") + xlim_tree(3) + theme_tree() 
  plots[[i]] <- p
}
combined_plot <- wrap_plots(plots, ncol = 2)
ggsave(file.path(figures_dir, "unique_genus_trees_collapsed_Mucor-Parasitella_removed_Radiomyces_Mycotypha.pdf"), combined_plot, width = 24, height = 24)

# How about certain variable Mucoraceae taxa?
#   2 unique genus-level trees
mucoraceae_genus_tips <- c("Benjaminiella", "Cokeromyces", "Mycotypha", "Mucor group D")
genus_trees_poly_radio_myco_muco <- lapply(genus_trees_poly_radio_myco, ape::drop.tip, tip = mucoraceae_genus_tips)
tree_index_filtered_poly_radio_myco_muco <- tree_index_filtered_poly_radio_myco |> mutate(genus_tree = genus_trees_poly_radio_myco_muco, genus_valid = !purrr::map_lgl(genus_tree, is.null))
tree_index_filtered_poly_radio_myco_muco <- tree_index_filtered_poly_radio_myco_muco |> mutate(topology_id = purrr::map_chr(genus_tree, \(tr) {
  if (is.null(tr)) {NA_character_} else {canonical_rooted_topology(tr)}}))
topology_lookup <- tree_index_filtered_poly_radio_myco_muco |> filter(!is.na(topology_id)) |> 
  count(topology_id, name = "n_trees") |> arrange(desc(n_trees), topology_id) |>
  mutate(
    topology = paste0("T", sprintf("%02d", row_number())),
    proportion = n_trees / sum(n_trees)
  )
tree_topology <- tree_index_filtered_poly_radio_myco_muco |>
  left_join(topology_lookup, by = "topology_id") |>
  select(tree_id, tree_type, n_tips, genus_valid, topology, topology_id)
#write_csv(tree_topology, file.path(data_dir, "topology_assignment_collapsed_Mucor-Parasitella_removed_Radiomyces_sub-Mucoraceae.csv"))
topology_summary <- tree_topology |> filter(!is.na(topology)) |> group_by(topology) |>
  summarise(
    n_trees = n(),
    n_concat = sum(tree_type == "concat"),
    n_astral = sum(tree_type == "astral"),
    datasets = paste(paste(tree_id, tree_type, sep = "_"), collapse = ", "), .groups = "drop") |>
  arrange(desc(n_trees), topology)
#write.csv(topology_summary, file.path(data_dir, "topology_summary_collapsed_Mucor-Parasitella_removed_Radiomyces_sub-Mucoraceae.csv"))
representative <- tree_topology |> arrange(topology) |> group_by(topology) |> slice(1) |> ungroup()
representative <- representative |> left_join(tree_index_filtered_poly_radio_myco_muco |> select(tree_id, tree_type, genus_tree), by = c("tree_id", "tree_type"))
representative <- representative |> left_join(topology_summary |> select(topology, datasets), by = c("topology"))
unique_genus_trees <- representative$genus_tree
class(unique_genus_trees) <- "multiPhylo"
length(unique_genus_trees)
plots <- list()
for (i in seq_along(unique_genus_trees)) {
  tree <- unique_genus_trees[[i]]
  dataset_text <- paste(strwrap(representative$datasets[i], width = 70), collapse = "\n")
  p <- ggtree(tree) + labs(title = representative$topology[i], subtitle = paste0("Datasets: ", dataset_text)) +
    geom_tiplab(size = 4, fontface = "italic") + xlim_tree(3) + theme_tree() 
  plots[[i]] <- p
}
combined_plot <- wrap_plots(plots, ncol = 2)
ggsave(file.path(figures_dir, "unique_genus_trees_collapsed_Mucor-Parasitella_removed_Radiomyces_subset-Mucoraceae1.pdf"), combined_plot, width = 24, height = 24)

# How about some more Mucoraceae?
#   1 unique genus-level tree
mucoraceae_genus_tips <- c("Benjaminiella", "Cokeromyces", "Mycotypha", "Mucor group D", "Choanephora", "Blakeslea", "Gilbertella")
genus_trees_poly_radio_myco_muco <- lapply(genus_trees_poly_radio_myco, ape::drop.tip, tip = mucoraceae_genus_tips)
tree_index_filtered_poly_radio_myco_muco <- tree_index_filtered_poly_radio_myco |> mutate(genus_tree = genus_trees_poly_radio_myco_muco, genus_valid = !purrr::map_lgl(genus_tree, is.null))
tree_index_filtered_poly_radio_myco_muco <- tree_index_filtered_poly_radio_myco_muco |> mutate(topology_id = purrr::map_chr(genus_tree, \(tr) {
  if (is.null(tr)) {NA_character_} else {canonical_rooted_topology(tr)}}))
topology_lookup <- tree_index_filtered_poly_radio_myco_muco |> filter(!is.na(topology_id)) |> 
  count(topology_id, name = "n_trees") |> arrange(desc(n_trees), topology_id) |>
  mutate(
    topology = paste0("T", sprintf("%02d", row_number())),
    proportion = n_trees / sum(n_trees)
  )
tree_topology <- tree_index_filtered_poly_radio_myco_muco |>
  left_join(topology_lookup, by = "topology_id") |>
  select(tree_id, tree_type, n_tips, genus_valid, topology, topology_id)
#write_csv(tree_topology, file.path(data_dir, "topology_assignment_collapsed_Mucor-Parasitella_removed_Radiomyces_sub-Mucoraceae.csv"))
topology_summary <- tree_topology |> filter(!is.na(topology)) |> group_by(topology) |>
  summarise(
    n_trees = n(),
    n_concat = sum(tree_type == "concat"),
    n_astral = sum(tree_type == "astral"),
    datasets = paste(paste(tree_id, tree_type, sep = "_"), collapse = ", "), .groups = "drop") |>
  arrange(desc(n_trees), topology)
#write.csv(topology_summary, file.path(data_dir, "topology_summary_collapsed_Mucor-Parasitella_removed_Radiomyces_sub-Mucoraceae.csv"))
representative <- tree_topology |> arrange(topology) |> group_by(topology) |> slice(1) |> ungroup()
representative <- representative |> left_join(tree_index_filtered_poly_radio_myco_muco |> select(tree_id, tree_type, genus_tree), by = c("tree_id", "tree_type"))
representative <- representative |> left_join(topology_summary |> select(topology, datasets), by = c("topology"))
unique_genus_trees <- representative$genus_tree
class(unique_genus_trees) <- "multiPhylo"
length(unique_genus_trees)
plots <- list()
for (i in seq_along(unique_genus_trees)) {
  tree <- unique_genus_trees[[i]]
  dataset_text <- paste(strwrap(representative$datasets[i], width = 70), collapse = "\n")
  p <- ggtree(tree) + labs(title = representative$topology[i], subtitle = paste0("Datasets: ", dataset_text)) +
    geom_tiplab(size = 4, fontface = "italic") + xlim_tree(3) + theme_tree() 
  plots[[i]] <- p
}
combined_plot <- wrap_plots(plots, ncol = 2)
ggsave(file.path(figures_dir, "unique_genus_trees_collapsed_Mucor-Parasitella_removed_Radiomyces_subset-Mucoraceae2.pdf"), combined_plot, width = 24, height = 24)

# Mucoraceae taxa: "Benjaminiella", "Cokeromyces", "Mycotypha", "Mucor group D", "Choanephora", "Blakeslea", "Gilbertella"
#   Concat vs ASTRAL - consensus in concat, three alternative topologies in ASTRAL

# Remove variable Mucoraceae and keep Radiomyces to see Radiomyces variation
#   Radiomyces as sister to Aphophysomyces, Saksenaea, Spinellus, and Phycomyces: all ClipKIT except for trimal−33_astral
#   Radiomyces as sister to Mucoraceae, Rhizopodaceae, etc.: all TrimAl except for clipkit−98_astral
mucoraceae_genus_tips <- c("Helicostylum", "Mucor group E", "Thamnidium", "Pilaira", "Mucor group F", "Mucor group G",
                            "Parasitella", "Mucor group B", "Mucor group A", "Actinomucor", "Mucor group C", "Choanephora",
                            "Blakeslea", "Gilbertella", "Benjaminiella", "Cokeromyces", "Mycotypha", "Mucor group D")
genus_trees_muco <- lapply(genus_trees, ape::drop.tip, tip = mucoraceae_genus_tips)
tree_index_muco <- tree_index_filtered |> mutate(genus_tree = genus_trees_muco, genus_valid = !purrr::map_lgl(genus_tree, is.null))
tree_index_muco <- tree_index_muco |> mutate(topology_id = purrr::map_chr(genus_tree, \(tr) {
  if (is.null(tr)) {NA_character_} else {canonical_rooted_topology(tr)}}))
topology_lookup <- tree_index_muco |> filter(!is.na(topology_id)) |> 
  count(topology_id, name = "n_trees") |> arrange(desc(n_trees), topology_id) |>
  mutate(
    topology = paste0("T", sprintf("%02d", row_number())),
    proportion = n_trees / sum(n_trees)
  )
tree_topology <- tree_index_muco |>
  left_join(topology_lookup, by = "topology_id") |>
  select(tree_id, tree_type, n_tips, genus_valid, topology, topology_id)
#write_csv(tree_topology, file.path(data_dir, "topology_assignment_removed_Mucoraceae.csv"))
topology_summary <- tree_topology |> filter(!is.na(topology)) |> group_by(topology) |>
  summarise(
    n_trees = n(),
    n_concat = sum(tree_type == "concat"),
    n_astral = sum(tree_type == "astral"),
    datasets = paste(paste(tree_id, tree_type, sep = "_"), collapse = ", "), .groups = "drop") |>
  arrange(desc(n_trees), topology)
#write.csv(topology_summary, file.path(data_dir, "topology_summary_removed_Mucoraceae.csv"))
representative <- tree_topology |> arrange(topology) |> group_by(topology) |> slice(1) |> ungroup()
representative <- representative |> left_join(tree_index_muco |> select(tree_id, tree_type, genus_tree), by = c("tree_id", "tree_type"))
representative <- representative |> left_join(topology_summary |> select(topology, datasets), by = c("topology"))
unique_genus_trees <- representative$genus_tree
class(unique_genus_trees) <- "multiPhylo"
length(unique_genus_trees)
plots <- list()
for (i in seq_along(unique_genus_trees)) {
  tree <- unique_genus_trees[[i]]
  dataset_text <- paste(strwrap(representative$datasets[i], width = 70), collapse = "\n")
  p <- ggtree(tree) + labs(title = representative$topology[i], subtitle = paste0("Datasets: ", dataset_text)) +
    geom_tiplab(size = 4, fontface = "italic") + xlim_tree(3) + theme_tree() 
  plots[[i]] <- p
}
combined_plot <- wrap_plots(plots, ncol = 2)
ggsave(file.path(figures_dir, "unique_genus_trees_removed_Mucoraceae.pdf"), combined_plot, width = 24, height = 24)


############################ CONSENSUS TREES ###################################

# Build with all genus trees, not just filtered ones
collapsed_results <- lapply(tree_index$tree, collapse_tree_by_genus, tip_genus = tip_genus_lookup)
genus_trees <- lapply(collapsed_results, `[[`, "tree")

# Build the strict consensus from all genus trees (p = 1)
strict_consensus_tree <- ape::consensus(genus_trees, p = 1, check.labels = TRUE, rooted = TRUE)
if (!setequal(strict_consensus_tree$tip.label, all_tips)) {
  stop("The strict consensus does not retain the complete genus tip set.")
}
saveRDS(strict_consensus_tree, file.path(data_dir, "strict_consensus_genus_tree.rds"))
ape::write.tree(strict_consensus_tree, file.path(data_dir, "strict_consensus_genus_tree.nwk"))
strict_consensus_plot <- ggtree(strict_consensus_tree) +
  geom_tiplab(size = 6, fontface = "italic") + xlim_tree(20) + theme_tree()
ggsave(file.path(figures_dir, "strict_consensus_genus_tree.pdf"), strict_consensus_plot, width = 12, height = 16)

# Build the majority consensus from all genus trees (p = 0.5)
majority_consensus_tree <- ape::consensus(genus_trees, p = 0.5, check.labels = TRUE, rooted = TRUE)
if (!setequal(majority_consensus_tree$tip.label, all_tips)) {
  stop("The majority consensus does not retain the complete genus tip set.")
}
saveRDS(majority_consensus_tree, file.path(data_dir, "majority_consensus_genus_tree.rds"))
ape::write.tree(majority_consensus_tree, file.path(data_dir, "majority_consensus_genus_tree.nwk"))
majority_consensus_plot <- ggtree(majority_consensus_tree) +
  geom_tiplab(size = 6, fontface = "italic") + xlim_tree(20) + theme_tree()
ggsave(file.path(figures_dir, "majority_consensus_genus_tree.pdf"), majority_consensus_plot, width = 12, height = 16)

# Color and label majority consensus tree as in Figure 1 of Stiller et al. (2024) 

# Base plot
majority_consensus_plot_colored <- ggtree(majority_consensus_tree, color = "grey30", linewidth = 1.5)
#ggsave(file.path(figures_dir, "majority_consensus_genus_tree_colored_base.pdf"), majority_consensus_plot_colored, width = 12, height = 16)

# Get genus and family information
majority_family_lookup <- samples |> select(genus = Tax_Genus, family = Tax_Family) |>
  filter(!is.na(genus), !is.na(family)) |> distinct()
ambiguous_families <- majority_family_lookup |> count(genus) |> filter(n > 1L) |> pull(genus)
if (length(ambiguous_families) > 0L) {
  stop(
    "Genera map to multiple taxonomic families: ",
    paste(ambiguous_families, collapse = ", ")
  )
}
missing_families <- setdiff(majority_consensus_tree$tip.label, majority_family_lookup$genus)
if (length(missing_families) > 0L) {
  stop(
    "No taxonomic family is available for genera: ",
    paste(missing_families, collapse = ", ")
  )
}
majority_family_lookup <- majority_family_lookup |> filter(genus %in% majority_consensus_tree$tip.label)
#   Split tibble into list of named character vectors
majority_family_groups <- split(majority_family_lookup$genus, majority_family_lookup$family)
#   Get tip coordinates from plot
family_tip_coordinates <- majority_consensus_plot_colored$data |> filter(isTip) |> transmute(genus = label, x, y)
family_plot_order <- family_tip_coordinates |>
  inner_join(majority_family_lookup, by = "genus") |>
  group_by(family) |>
  summarise(y = mean(y), .groups = "drop") |>
  arrange(desc(y)) |>
  pull(family)

# Palette information
#   ColorBrewer's colorblind-safe Paired palette has 12 colors; reuse them in tree order.
paired_colors <- RColorBrewer::brewer.pal(12, "Paired")
if (length(family_plot_order) > length(paired_colors)) {
  message("Reusing ColorBrewer Paired colors for ", length(family_plot_order), " families.")
}
majority_family_colors <- setNames(rep(paired_colors, length.out = length(family_plot_order)), family_plot_order)
#   Convert hex to RGB (normalizing to 0 -> 1)
family_rgb <- grDevices::col2rgb(majority_family_colors) / 255
#   Convert standard RGB to linear RGB...
family_rgb_linear <- ifelse(family_rgb <= 0.04045, family_rgb / 12.92, ((family_rgb + 0.055) / 1.055) ^ 2.4)
#   Calculate relative luminance... 
family_luminance <- colSums(family_rgb_linear * c(0.2126, 0.7152, 0.0722))

# Construct dataframe for family labelling information
family_label_data <- purrr::imap_dfr(majority_family_groups, \(genera, family) {
  family_tips <- family_tip_coordinates |> filter(genus %in% genera)
  family_node <- if (length(genera) == 1L) {
    match(genera, majority_consensus_tree$tip.label)
  } else {
    ape::getMRCA(majority_consensus_tree, genera)
  }
  family_descendants <- if (length(genera) == 1L) {
    genera
  } else {
    ape::extract.clade(majority_consensus_tree, node = family_node)$tip.label
  }
  if (!setequal(family_descendants, genera)) {
    stop("Taxonomic family is not monophyletic in the majority consensus: ", family)
  }
  if (nrow(family_tips) != length(genera)) {
    stop("Could not locate all genus tips for taxonomic family: ", family)
  }
  #   TRUE or FALSE for vertical label
  vertical_label <- length(genera) >= 3L
  panel_xmin <- max(family_tip_coordinates$x) + 6
  panel_xmax <- if (vertical_label) panel_xmin + 1.4 else panel_xmin + 7
  #   Band: translucent background behind the genus names.
  #   Panel: solid-colored box containing the family name.
  #   The band extends all the way behind the panel, which is why band_xmax = panel_xmax
  tibble(
    family = family,
    family_node = family_node,
    ymin = min(family_tips$y) - 0.45,
    ymax = max(family_tips$y) + 0.45,
    label_y = mean(family_tips$y),
    band_xmin = max(family_tip_coordinates$x) + 0.1,
    band_xmax = panel_xmax,
    panel_xmin = panel_xmin,
    panel_xmax = panel_xmax,
    panel_fill = majority_family_colors[family],
    label_color = if (family_luminance[family] > 0.18) "family_text_dark" else "family_text_light",
    label_angle = if (vertical_label) 90 else 0
  )
})

# Color each family's stem, its vertical connector, and its descendants.
family_nodes <- purrr::map2_dfr(family_label_data$family, family_label_data$family_node, \(family, node) {
  tibble(
    node = unique(c(node, phangorn::Descendants(majority_consensus_tree, node, type = "all"))),
    family = family
  )
})
family_branch_data <- majority_consensus_plot_colored$data |>
  select(node, parent, x, y) |> inner_join(family_nodes, by = "node") |>
  left_join(
    majority_consensus_plot_colored$data |> transmute(parent = node, parent_x = x, parent_y = y),
    by = "parent"
  )

# Final plot
#   Change alpha of first geom_rect to darken or lighten colored boxes around genera
majority_consensus_plot_colored <- majority_consensus_plot_colored +
  geom_segment(data = family_branch_data,
    aes(x = parent_x, xend = x, y = y, yend = y, color = family),
    inherit.aes = FALSE, linewidth = 1.6, lineend = "round") +
  geom_segment(
    data = family_branch_data,
    aes(x = parent_x, xend = parent_x, y = parent_y, yend = y, color = family),
    inherit.aes = FALSE, linewidth = 1.6, lineend = "round") +
  geom_rect(data = family_label_data,
    aes(xmin = band_xmin, xmax = band_xmax, ymin = ymin, ymax = ymax, fill = majority_family_colors[family]),
    inherit.aes = FALSE, alpha = 0.15, color = NA) +
  geom_tiplab(size = 10, fontface = "italic", color = "grey20", align = TRUE,
    linetype = "blank", linesize = 0, offset = 0.1) +
  geom_rect(data = family_label_data, aes(xmin = panel_xmin, xmax = panel_xmax, ymin = ymin, ymax = ymax, fill = panel_fill),
    inherit.aes = FALSE, color = NA) +
  geom_text(data = family_label_data, aes(x = (panel_xmin + panel_xmax) / 2, y = label_y, label = family, angle = label_angle, color = label_color),
    inherit.aes = FALSE, fontface = "bold.italic", size = 6) +
  scale_color_manual(values = c(majority_family_colors, family_text_dark = "black", family_text_light = "white"), guide = "none") +
  scale_fill_identity(guide = "none") + xlim_tree(20) + theme_tree()
ggsave(file.path(figures_dir, "majority_consensus_genus_tree_colored.pdf"), majority_consensus_plot_colored, width = 18, height = 24, dpi = 300)
