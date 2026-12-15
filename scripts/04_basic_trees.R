############################## LOAD LIBRARIES ##################################

# General libraries
library(ape) # Analyses of Phylogenetics and Evolution
library(phytools) # Phylogenetic Tools for Comparative Biology (and Other Things)
library(readxl) # read_excel function
library(tidyverse) # The 'tidyverse' is a set of packages that work in harmony because they share common data representations and 'API' design

# Phylogenetic packages from the lab of Guangchuang Yu (https://github.com/YuLab-SMU)
library(ggtree) # https://github.com/YuLab-SMU/ggtree
library(tidytree) # https://github.com/YuLab-SMU/tidytree
library(treeio) # https://github.com/YuLab-SMU/treeio

# Useful library-related commands
installed.packages() # see which packages are installed
sessionInfo() # see which packages are loaded and other session information


################################# CONFIG #######################################

getwd()
trim_options <- c("clipkit", "clipkit2", "trimal")
threshold_options <- c("33", "75", "90", "95", "98", "99", "100")
dataset_df <- expand.grid(trim_options, threshold_options)
dataset_options <- paste(dataset_df$Var1, dataset_df$Var2, sep = "-")
dataset_options <- dataset_options[order(dataset_df$Var1, as.numeric(dataset_df$Var2))]

for (num in c(1:21)) {

dataset <- dataset_options[num]
astral_dir <- file.path("phylo", "coalescence", dataset)
concat_dir <- file.path("phylo", "concat", dataset)
figures_dir <- file.path("figures", "trees", dataset)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)


############################ HELPER FUNCTIONS ##################################

# Rename tips and reroot tree
rename_tips <- function(tree, samples) {
  tree$tip.label <- samples$Tree_Formatted[match(tree$tip.label, samples$Tree_Original)]
  tree
}
root_tree <- function(tree, node, position = 0.5, root_edge = 0.1) {
  tree <- reroot(tree, node.number = node, position = position)
  tree$root.edge <- root_edge
  tree
}
root_tree_by_outgroup_mrca <- function(tree, outgroups, position = 0.5, root_edge = 0.1) {
  
  # Check that all outgroups are present
  missing <- setdiff(outgroups, tree$tip.label)
  
  if (length(missing) > 0) {
    warning("Missing outgroup taxa: ", paste(missing, collapse = ", "))
    return(NULL)
  }
  
  # Find MRCA of the three outgroup taxa
  mrca_node <- ape::getMRCA(tree, outgroups)
  
  if (is.null(mrca_node) || is.na(mrca_node)) {
    warning("Could not identify outgroup MRCA")
    return(NULL)
  }
  
  # Root at the MRCA
  tree <- reroot(tree, node.number = mrca_node, position = position)
  tree$root.edge <- root_edge
  tree
}

# Label nodes
plot_tree_nodes <- function(tree, outfile) {
  p <- ggtree(tree) + geom_tiplab(size = 3) + geom_nodelab(aes(label = node), hjust = -0.3) + xlim_tree(0.5)
  ggsave(outfile, p, height = 40, width = 10)
  invisible(p)
}

# Map nodes
get_desc_tips <- function(tree, node) { 
  n <- length(tree$tip.label) 
  queue <- node 
  tips <- c() 
  while (length(queue) > 0) { 
    current <- queue[1] 
    queue <- queue[-1] 
    children <- tree$edge[tree$edge[,1] == current, 2] 
    tips <- c(tips, tree$tip.label[children[children <= n]]) 
    queue <- c(queue, children[children > n]) 
  } 
  paste(sort(tips), collapse = "\t") 
}
get_split_key <- function(tree, node) {
  desc <- strsplit(get_desc_tips(tree, node), "\t")[[1]]
  all_tips <- sort(tree$tip.label)
  other <- setdiff(all_tips, desc)
  side1 <- paste(sort(desc), collapse = "\t")
  side2 <- paste(sort(other), collapse = "\t")
  paste(sort(c(side1, side2)), collapse = " || ")
}
map_nodes_by_split <- function(original_tree, rerooted_tree) {
  n_orig <- length(original_tree$tip.label)
  n_new  <- length(rerooted_tree$tip.label)
  old_nodes <- (n_orig + 1):(n_orig + original_tree$Nnode)
  new_nodes <- (n_new + 1):(n_new  + rerooted_tree$Nnode)
  old_keys <- sapply(old_nodes, \(nd) get_split_key(original_tree, nd))
  new_keys <- sapply(new_nodes, \(nd) get_split_key(rerooted_tree, nd))
  data.frame(
    old_node = old_nodes,
    new_node = new_nodes[match(old_keys, new_keys)]
  )
}

# Load tree and make bootstrap and concordance df
#   1 is added to cf stat_node to get old_node because rooting the tree adds a node **I think**
#   The resulting tree labels matches what is displayed in figtree 
load_tree <- function(tree_file, samples, root_node = NULL, figure_file, root_edge = 0.01) {
  phy <- read.tree(tree_file) |> rename_tips(samples)
  if (is.null(root_node)) {
    plot_tree_nodes(phy, figure_file)
    return(phy)
  }
  if (root_node == "automatic") {
    outgroups <- c("Umbelopsis nana GCA_054906655.1", "Umbelopsis ramanniana GCA_025399195.1", "Umbelopsis isabellina GCA_016758905.1")
    rooted <- root_tree_by_outgroup_mrca(phy, outgroups = outgroups)
  } else {
    rooted <- root_tree(phy, node = root_node)
  }
  plot_tree_nodes(rooted, figure_file)
  node_map <- map_nodes_by_split(phy, rooted)
  list(phy = phy, rooted_phy = rooted, node_map = node_map)
}
read_cf <- function(file, cf_offset = 1) {
  read.table(file, header = TRUE, sep = "\t", comment.char = "#") |>
    rename(stat_node = 1) |> mutate(old_node = stat_node + cf_offset)
}
build_table <- function(tree, node_map, gcf_file, scf_file, cf_offset = 1) {
  gcf_df <- read_cf(gcf_file, cf_offset)
  scf_df <- read_cf(scf_file, cf_offset)
  bootstrap_or_localpp <- suppressWarnings(as.numeric(tree$node.label))
  bootstrap_or_localpp_df <- tibble(
    old_node = (length(tree$tip.label) + 1):(length(tree$tip.label) + tree$Nnode),
    bootstrap_or_localpp = bootstrap_or_localpp
  )
  df <- node_map |> 
    full_join(bootstrap_or_localpp_df, by = "old_node") |>
    full_join(gcf_df, by = "old_node") |>
    full_join(scf_df, by = "old_node") |>
    rename(node = new_node)
  df
}

# --- Split-based alternative to stat_node + cf_offset ---
#   IQ-TREE IDs in cf.stat match numeric internal labels in the corresponding .cf.branch tree.
#   Map those branch splits to the plotted tree; ape's internal node numbers are not IQ-TREE IDs.
read_cf_by_id <- function(file) {
  read.table(file, header = TRUE, sep = "\t", comment.char = "#") |>
    rename(stat_node = 1) |> mutate(ref_node = stat_node)
}
map_cf_stat_to_tree <- function(ref_branch_file, cf_file, samples, rooted_tree) {
  ref_tree <- read.tree(ref_branch_file) |> rename_tips(samples)
  ref_nodes <- (length(ref_tree$tip.label) + 1):(length(ref_tree$tip.label) + ref_tree$Nnode)
  target_nodes <- (length(rooted_tree$tip.label) + 1):(length(rooted_tree$tip.label) + rooted_tree$Nnode)
  ref_splits <- tibble(
    old_node = ref_nodes,
    ref_node = as.integer(ref_tree$node.label),
    split_key = vapply(ref_nodes, \(node) get_split_key(ref_tree, node), character(1))
  )
  target_splits <- tibble(
    node = target_nodes,
    split_key = vapply(target_nodes, \(node) get_split_key(rooted_tree, node), character(1))
  )
  split_map <- inner_join(ref_splits, target_splits, by = "split_key")
  cf_df <- read_cf_by_id(cf_file)
  df <- split_map |>
    left_join(cf_df, by = "ref_node")
  n_unmatched <- sum(is.na(df$stat_node))
  if (n_unmatched > 0) {
    warning(n_unmatched, " of ", nrow(df), " nodes in ", ref_branch_file, " had no matching row in ", cf_file)
  }
  df
}
build_table_by_split <- function(tree, rooted_tree, node_map, samples, gcf_ref_branch, gcf_file, scf_ref_branch, scf_file) {
  gcf_df <- map_cf_stat_to_tree(gcf_ref_branch, gcf_file, samples, rooted_tree) |>
    select(-ref_node, -old_node)
  scf_df <- map_cf_stat_to_tree(scf_ref_branch, scf_file, samples, rooted_tree) |>
    select(-ref_node, -old_node)
  bootstrap_or_localpp <- suppressWarnings(as.numeric(tree$node.label))
  bootstrap_or_localpp_df <- tibble(
    old_node = (length(tree$tip.label) + 1):(length(tree$tip.label) + tree$Nnode),
    bootstrap_or_localpp = bootstrap_or_localpp
  )
  node_map |>
    full_join(bootstrap_or_localpp_df, by = "old_node") |>
    rename(node = new_node) |>
    full_join(full_join(gcf_df, scf_df, by = "node", suffix = c(".gcf", ".scf")), by = "node")
}

# Pie chart functions
make_node_pies <- function(cf_df, cols = c("gCF", "gDF1", "gDF2", "gDFP"), colors = c("darkgreen", "firebrick1", "pink", "grey90"), alpha = 1) {
  pies <- nodepie(data = cf_df, cols = cols, alpha = alpha)
  pies <- lapply(pies, function(g) {g + scale_fill_manual(values = colors)})
  pies
}

# Plot functions
#   There is no way to pass min_branch_length as a variable because variables are called from the df, not globally, when passed in aesthetic... 
base_layers <- list(geom_tiplab(size = 3), geom_rootedge(), geom_treescale(y = -1), xlim_tree(2.4))
plot_support_tree <- function(tree, cf_df, support = "bootstrap_or_localpp", outfile = NULL, node_size = 3, height = 40, width = 10) {
  p <- ggtree(tree) %<+% cf_df + base_layers + 
    geom_nodelab(aes(x = branch, label = round(.data[[support]])), size = node_size, nudge_y = 0.5)
  if (!is.null(outfile)) {
    ggsave(outfile, plot = p, height = height, width = width)
  }
  p
}
plot_combined_support_tree <- function(tree, cf_df, outfile = NULL, node_size = 3, height = 40, width = 10) {
  p <- ggtree(tree) %<+% cf_df + base_layers + 
    geom_nodelab(aes(x = branch, label = round(gCF), subset = gCF >= 50), size = node_size, nudge_y = 0.5) + 
    geom_nodelab(aes(x = branch, label = round(gCF), subset = gCF < 50), color = "firebrick1", size = node_size, nudge_y = 0.5) + 
    geom_nodelab(aes(x = branch, label = round(sCF), subset = sCF >= 50), size = node_size, nudge_y = -0.5) + 
    geom_nodelab(aes(x = branch, label = round(sCF), subset = sCF < 50), color = "firebrick1", size = node_size, nudge_y = -0.5)
  if (!is.null(outfile)) {
    ggsave(outfile, plot = p, height = height, width = width)
  }
  p
}
plot_combined_support_tree_subset <- function(tree, cf_df, outfile = NULL, node_size = 3, height = 40, width = 10) {
  p <- ggtree(tree) %<+% cf_df + base_layers + 
    geom_nodelab(aes(x = branch, label = round(gCF), subset = gCF >= 50 & branch.length >= 0.01), size = node_size, nudge_y = 0.5) + 
    geom_nodelab(aes(x = branch, label = round(gCF), subset = gCF < 50 & branch.length >= 0.01), color = "firebrick1", size = node_size, nudge_y = 0.5) + 
    geom_nodelab(aes(x = branch, label = round(sCF), subset = sCF >= 50 & branch.length >= 0.01), size = node_size, nudge_y = -0.5) + 
    geom_nodelab(aes(x = branch, label = round(sCF), subset = sCF < 50 & branch.length >= 0.01), color = "firebrick1", size = node_size, nudge_y = -0.5)
  if (!is.null(outfile)) {
    ggsave(outfile, plot = p, height = height, width = width)
  }
  p
}
plot_pie_tree <- function(tree, pies, cladogram = FALSE, exclude = FALSE, min_branch_length = 0.01, outfile = NULL, node_size = 3, height = 40, width = 10, xlim_value = if (cladogram) 20 else 0.5) {
  p <- ggtree(tree, branch.length = if (cladogram) "none" else "branch.length") +
    geom_tiplab(size = 3) + geom_rootedge() + xlim_tree(xlim_value)
  if (exclude && !is.null(tree$edge.length)) {
    # Nodes with short incoming branches
    short_nodes <- tree$edge[, 2][tree$edge.length < min_branch_length]
    # Remove pie charts for those nodes
    pies <- pies[!names(pies) %in% as.character(short_nodes)]
  }
  p <- inset(p, pies, width = .04, height = .04, hjust = 0.005, x = "branch")
  if (!is.null(outfile)) {
    ggsave(outfile, plot = p, height = height, width = width)
  }
  p
}


################################ LOAD DATA #####################################

# Sample information
samples <- read_excel(file.path("data", "samples.xlsx"))

# Explore nodes to find root
astral_tree <- load_tree(file.path(astral_dir, "astral_species.tree"), samples, figure_file = file.path(figures_dir, "astral_nodes.pdf"))
concat_tree <- load_tree(file.path(concat_dir, "concat.treefile"), samples, figure_file = file.path(figures_dir, "concat_nodes.pdf"))

# Load trees
#   concat, cf_offset = 1 is good for both gCF and sCF
#   astral, cf_offset = 0 is good for gCF, for sCF not -1, 0, 1, 2, or 3... what's the shift??? 
#     Because astral_species.tree is rooted. When parsed with IQ-TRE scfl, it unroots the rooted tree creating a trifurcation, destroying the matching structure
astral_tree <- load_tree(file.path(astral_dir, "astral_species.tree"), samples, root_node = "automatic", figure_file = file.path(figures_dir, "astral_rooted_nodes.pdf"))
astral_cf <- build_table(tree = astral_tree$phy, gcf_file = file.path(astral_dir, "gcf.cf.stat"), scf_file = file.path(astral_dir, "scfl.cf.stat"), node_map = astral_tree$node_map, cf_offset = 3)
concat_tree <- load_tree(file.path(concat_dir, "concat.treefile"), samples, root_node = "automatic", figure_file = file.path(figures_dir, "concat_rooted_nodes.pdf"))
concat_cf <- build_table(tree = concat_tree$phy, gcf_file = file.path(concat_dir, "good_gconcord.cf.stat"), scf_file = file.path(concat_dir, "good_sconcord.cf.stat"), node_map = concat_tree$node_map)

# Split-based (bipartition) alternative to compare against the cf_offset approach above
#   Uses each stat file's own <prefix>.cf.tree as the reference for matching, instead of guessing a shift
astral_cf_v2 <- build_table_by_split(
  tree = astral_tree$phy, rooted_tree = astral_tree$rooted_phy, node_map = astral_tree$node_map, samples = samples,
  gcf_ref_branch = file.path(astral_dir, "gcf.cf.branch"), gcf_file = file.path(astral_dir, "gcf.cf.stat"),
  scf_ref_branch = file.path(astral_dir, "scfl.cf.branch"), scf_file = file.path(astral_dir, "scfl.cf.stat")
)
concat_cf_v2 <- build_table_by_split(
  tree = concat_tree$phy, rooted_tree = concat_tree$rooted_phy, node_map = concat_tree$node_map, samples = samples,
  gcf_ref_branch = file.path(concat_dir, "good_gconcord.cf.branch"), gcf_file = file.path(concat_dir, "good_gconcord.cf.stat"),
  scf_ref_branch = file.path(concat_dir, "good_sconcord.cf.branch"), scf_file = file.path(concat_dir, "good_sconcord.cf.stat")
)

# Save the species tree
write.tree(astral_tree$rooted_phy, file = file.path(astral_dir, "rooted_species_tree.nwk"))
write.tree(concat_tree$rooted_phy, file = file.path(concat_dir, "rooted_species_tree.nwk"))
saveRDS(astral_tree$rooted_phy, file = file.path(astral_dir, "rooted_species_tree.rds"))
saveRDS(concat_tree$rooted_phy, file = file.path(concat_dir, "rooted_species_tree.rds"))
write.table(astral_cf_v2 |> select(-split_key.gcf, -split_key.scf, -treeDF1, -treeDF2), file = file.path(astral_dir, "rooted_concordance.tsv"), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
write.table(concat_cf_v2 |> select(-split_key.gcf, -split_key.scf, -treeDF1, -treeDF2), file = file.path(concat_dir, "rooted_concordance.tsv"), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")


############################## BASIC PLOTS #####################################

# Plot trees
#   switch() avoids lengthy if-else statements. It evaluates support and says if switch this then support_type that
trees <- list(
  astral = list(tree = astral_tree, cf = astral_cf_v2, support_type = "localPP"),
  concat = list(tree = concat_tree, cf = concat_cf_v2, support_type = "bootstrap")
)
for (analysis in names(trees)) {
  tree <- trees[[analysis]]$tree
  cf <- trees[[analysis]]$cf
  primary_support <- trees[[analysis]]$support_type
  for (support in c("bootstrap_or_localpp", "gCF", "sCF")) {
    support_type <- switch(
      support,
      bootstrap_or_localpp = primary_support,
      gCF = "gCF",
      sCF = "sCF"
    )
    plot_support_tree(tree$rooted_phy, cf, support = support, outfile = file.path(figures_dir, paste0(analysis, "_", support_type, ".pdf")))
  }
  combined_support_tree <- plot_combined_support_tree(tree$rooted_phy, cf, outfile = file.path(figures_dir, paste0(analysis, "_combined_concordance.pdf")))
  combined_support_tree_subset <- plot_combined_support_tree_subset(tree$rooted_phy, cf, outfile = file.path(figures_dir, paste0(analysis, "_combined_concordance_subset.pdf")))
  gcf_pies <- make_node_pies(cf)
  cladogram_pies <- plot_pie_tree(tree$rooted_phy, gcf_pies, outfile = file.path(figures_dir, paste0(analysis, "_cladogram_gCF_pies.pdf")), xlim_value = 45, cladogram = TRUE)
  phylogram_pies <- plot_pie_tree(tree$rooted_phy, gcf_pies, outfile = file.path(figures_dir, paste0(analysis, "_gCF_pies.pdf")), xlim_value = 2.4)
  phylogram_pies_subset <- plot_pie_tree(tree$rooted_phy, gcf_pies, outfile = file.path(figures_dir, paste0(analysis, "_gCF_pies_subset.pdf")), xlim_value = 2.4, exclude = TRUE)
}

# Tanglegram
#   With cophylo from phytools, an association table is required unless the tips match exactly
#     seqequal returns TRUE if sets are identical, FALSE if there are any mismatches
#   Ladderize the trees with right = FALSE to force the outgroup on the bottom
#   fsize = font size
setequal(astral_tree$rooted_phy$tip.label, concat_tree$rooted_phy$tip.label) 
tree1 <- ladderize(astral_tree$rooted_phy, right = FALSE)
tree2 <- ladderize(concat_tree$rooted_phy, right = FALSE)
cophylo_obj <- cophylo(tree1, tree2)
pdf(file.path(figures_dir, "cophylo.pdf"), width = 20, height = 40)
plot(cophylo_obj, fsize = 0.8, space = 20, link.type = "curved", link.col = make.transparent("navy", 0.3), link.lwd = 1.75)
dev.off()

}