############################## LOAD LIBRARIES ##################################

# General libraries
library(ape) # Analyses of Phylogenetics and Evolution
library(phytools) # Phylogenetic Tools for Comparative Biology (and Other Things)
library(readxl) # read_excel function
library(tidyverse) # The 'tidyverse' is a set of packages that work in harmony because they share common data representations and 'API' design

# Phylogenetic packages from the lab of Prof. Guangchuang Yu (https://github.com/YuLab-SMU)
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
concat_dir <- file.path("phylo", "concat", dataset)
figures_dir <- file.path("figs", "trees", dataset, "taxonomy_plots")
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
load_concat_tree <- function(tree_file, samples, root_node = NULL, root_edge = 0.01) {
  phy <- read.tree(tree_file) |> rename_tips(samples)
  if (is.null(root_node)) {
    return(phy)
  }
  rooted <- root_tree(phy, node = root_node, root_edge = root_edge)
  node_map <- map_nodes_by_split(phy, rooted)
  list(phy = phy, rooted_phy = rooted, node_map = node_map)
}
read_cf <- function(file) {
  read.table(file, header = TRUE, sep = "\t", comment.char = "#") |>
    rename(stat_node = 1) |> mutate(old_node = stat_node + 1)
}
build_table <- function(tree, node_map, gcf_file, scf_file) {
  gcf_df <- read_cf(gcf_file)
  scf_df <- read_cf(scf_file)
  bootstrap <- tibble(
    old_node = (length(tree$tip.label) + 1):(length(tree$tip.label) + tree$Nnode),
    bootstrap = as.numeric(tree$node.label)
  )
  df <- node_map %>% 
    full_join(bootstrap, by = "old_node") %>%
    full_join(gcf_df, by = "old_node") %>%
    full_join(scf_df, by = "old_node") %>%
    rename(node = new_node)
  df
}

# Pie charts
make_node_pies <- function(cf_df, cols = c("gCF", "gDF1", "gDF2", "gDFP"), colors = c("darkgreen", "firebrick1", "pink", "grey90"), alpha = 1) {
  pies <- nodepie(data = cf_df, cols = cols, alpha = alpha)
  pies <- lapply(pies, function(g) {g + scale_fill_manual(values = colors)})
  pies
}

# Identify taxonomic MRCA nodes
get_taxon_nodes <- function(phy, samples, level = c("family", "genus")) {
  level <- match.arg(level)
  # Select the appropriate taxonomy column
  tax_col <- if (level == "family") "Tax_Family" else "Tax_Genus"
  taxon_df <- samples |> select(all_of(tax_col), Tree_Formatted) |>
    filter(!is.na(.data[[tax_col]]), !is.na(Tree_Formatted)) |>
    distinct() |> group_by(.data[[tax_col]]) |> 
    summarise(tips = list(Tree_Formatted), .groups = "drop")
  taxon_nodes <- map_dfr(seq_len(nrow(taxon_df)), function(i) {
    taxon <- taxon_df[[tax_col]][i]
    taxon_tips <- taxon_df$tips[[i]]
    # Keep only tips actually present in the tree
    taxon_tips <- intersect(taxon_tips, phy$tip.label)
    # No tips from this taxon are present in the tree
    if (length(taxon_tips) == 0) {
      return(tibble(taxon = taxon, node = NA_integer_, tip = NA))
      }
    # A taxon represented by only one tip doesn't have an internal node
    if (length(taxon_tips) == 1) {
      return(tibble(taxon = taxon, node = match(taxon_tips, phy$tip.label), tip = TRUE))
    }
    # Find the MRCA of all tips in the taxon
    node <- getMRCA(phy, taxon_tips)
    tibble(taxon = taxon, node = node, tip = FALSE)
  })
  taxon_nodes
}

# Basic tree plots
base_layers <- list(geom_tiplab(size = 3), geom_rootedge(), geom_treescale(y = -1), xlim_tree(2.4))
plot_support_tree <- function(tree, cf_df, support = "bootstrap", outfile = NULL, node_size = 3, height = 40, width = 10) {
  p <- ggtree(tree) %<+% cf_df + base_layers + 
    geom_nodelab(aes(x = branch, label = round(.data[[support]])), size = node_size, nudge_y = 0.5)
  if (!is.null(outfile)) {
    ggsave(outfile, plot = p, height = height, width = width)
  }
  p
}
plot_combined_support_tree <- function (tree, cf_df, outfile = NULL, node_size = 3, height = 40, width = 10) {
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
plot_combined_support_tree_subset <- function (tree, cf_df, outfile = NULL, node_size = 3, height = 40, width = 10) {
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
    short_nodes <- tree$edge[, 2][tree$edge.length < min_branch_length]
    pies <- pies[!names(pies) %in% as.character(short_nodes)]}
  p <- inset(p, pies, width = .04, height = .04, hjust = 0.005, x = "branch")
  if (!is.null(outfile)) {
    ggsave(outfile, plot = p, height = height, width = width)}
  p
}

# Taxonomy tree plots
color_clades <- "grey85"
color_families <- "blue"
plot_taxon_collapsed <- function(tree, nodes_df, cf_df = NULL, support = FALSE, pies = NULL, exclude = FALSE, min_branch_length = 0.01, focus_taxon = NULL, outfile = NULL, scale = 0.1, height = 10, width = 10, treescale_y = 40, xmax = NULL, bar_width = NULL, pie_size = 0.08) {
  
  p <- ggtree(tree) %<+% cf_df + geom_tiplab(size = 3) + geom_rootedge()
  
  # Add support labels
  node_size <- 3
  if (support) {
    p <- p + 
      geom_nodelab(aes(x = branch, label = round(gCF), subset = gCF >= 50 & branch.length >= 0.01), size = node_size, nudge_y = 0.5) + 
      geom_nodelab(aes(x = branch, label = round(gCF), subset = gCF < 50 & branch.length >= 0.01), color = "firebrick1", size = node_size, nudge_y = 0.5) + 
      geom_nodelab(aes(x = branch, label = round(sCF), subset = sCF >= 50 & branch.length >= 0.01), size = node_size, nudge_y = -0.5) + 
      geom_nodelab(aes(x = branch, label = round(sCF), subset = sCF < 50 & branch.length >= 0.01), color = "firebrick1", size = node_size, nudge_y = -0.5)
  }
  
  # Get nodes to collapse
  nodes_to_collapse <- nodes_df %>% filter(!tip)
  if (!is.null(focus_taxon)) {
    nodes_to_collapse <- filter(nodes_to_collapse, taxon != focus_taxon)
  }
  
  # Scale clades to collapse
  for (n in nodes_to_collapse$node)
    p <- scaleClade(p, node = n, scale = scale)
  
  # Collapse clades
  for (n in nodes_to_collapse$node)
    p <- collapse(p, node = n, mode = "mixed", fill = color_clades, alpha = 0.5)
  
  # Add label
  for (i in seq_len(nrow(nodes_df))) {
    p <- p + geom_cladelab(node = nodes_df$node[i], label = nodes_df$taxon[i], align = FALSE, 
                           offset = ifelse(identical(nodes_df$taxon[i], focus_taxon), 0.6, ifelse(nodes_df$tip[i], 0.6, 0)),
                           textcolor = color_families)
  }
  
  # Add some padding around tree (more needed on top for large Rhizopodaceae clade)
  if (is.null(xmax)) {
    xmax <- max(p$data$x, na.rm = TRUE) * 1.4
  }
  yrange <- range(p$data$y, na.rm = TRUE)
  p <- p + coord_cartesian(xlim = c(0, xmax), ylim = c(yrange[1] - 3, yrange[2] + 9)) 
  #message("Tree xmax = ", xmax) 
  #message("Tree x range = ", paste(range(p$data$x, na.rm = TRUE), collapse = " - "))
  
  # Tree scale
  treescale_y <- yrange[1] - 2 # 2 units below the lowest tip 
  #treescale_y <- min(p$data$y, na.rm = TRUE) - 0.05 * diff(yrange) # scale bar 5% below the tree regardless of its size
  if (is.null(bar_width)) {
    p <- p + geom_treescale(x = 0, y = treescale_y)
  } else {
    p <- p + geom_treescale(x = 0, y = treescale_y, width = bar_width)
  }
  
  # Add pie charts
  if (!is.null(pies)) {
    good_nodes <- p$data %>% filter(
      node %in% as.numeric(names(pies)),
      is.finite(x),
      is.finite(y)) %>% pull(node)
    message("Number of pies: ", length(pies))
    message("Number of good nodes: ", length(good_nodes))
    #message("Dropped nodes: ", paste(setdiff(names(pies), good_nodes), collapse = ", ")) # verbose, good for debugging
    pies <- pies[as.character(good_nodes)]
    if (exclude && !is.null(tree$edge.length)) {
      # Nodes with short incoming branches
      short_nodes <- tree$edge[, 2][tree$edge.length < min_branch_length]
      # Remove pie charts for those nodes
      pies <- pies[!names(pies) %in% as.character(short_nodes)]
    }
    p <- inset(p, pies, width = pie_size, height = pie_size, x = "branch")
  }
  
  # Save tree
  if (!is.null(outfile)) ggsave(outfile, p, height = height, width = width)
  p
}


################################ LOAD DATA #####################################

# Sample information
samples <- read_excel(file.path("data", "samples.xlsx"))

# Load tree
root_node <- 542
concat_tree <- load_concat_tree(file.path(concat_dir, "concat.treefile"), samples, root_node = root_node)
concat_cf <- build_table(tree = concat_tree$phy, gcf_file = file.path(concat_dir, "good_gconcord.cf.stat"), scf_file = file.path(concat_dir, "good_sconcord.cf.stat"), node_map = concat_tree$node_map)


################################ PLOTS #########################################

# Bootstrap, gCF, sCF
for (support in c("bootstrap", "gCF", "sCF")) {
  support_tree <- plot_support_tree(concat_tree$rooted_phy, concat_cf, support = support)
}

# Combined gCF and sCF
combined_support_tree <- plot_combined_support_tree(concat_tree$rooted_phy, concat_cf)

# Combined gCF and sCF with short branch labels excluded
combined_support_tree_subset <- plot_combined_support_tree_subset(concat_tree$rooted_phy, concat_cf)

# Plot pie charts
gcf_pies <- make_node_pies(concat_cf)
cladogram_pies <- plot_pie_tree(concat_tree$rooted_phy, gcf_pies, xlim_value = 45, cladogram = TRUE)
phylogram_pies <- plot_pie_tree(concat_tree$rooted_phy, gcf_pies, xlim_value = 2.4)
phylogram_pies_subset <- plot_pie_tree(concat_tree$rooted_phy, gcf_pies, xlim_value = 2.4, exclude = TRUE)

# Get family nodes
family_nodes_df <- get_taxon_nodes(concat_tree$rooted_phy, samples, level = "family")

# Collapse nodes by family
bar_width <- 0.1
collapsed_families <- plot_taxon_collapsed(tree = concat_tree$rooted_phy, nodes_df = family_nodes_df, cf_df = concat_cf, support = FALSE, bar_width = bar_width, outfile = file.path(figures_dir, "families_collapsed_all.pdf"))
collapsed_families <- plot_taxon_collapsed(tree = concat_tree$rooted_phy, nodes_df = family_nodes_df, cf_df = concat_cf, support = TRUE, bar_width = bar_width, outfile = file.path(figures_dir, "families_collapsed_all_support.pdf"))
collapsed_families_pies <- plot_taxon_collapsed(tree = concat_tree$rooted_phy, nodes_df = family_nodes_df, cf_df = concat_cf, pies = gcf_pies, bar_width = bar_width, pie_size = 0.04, outfile = file.path(figures_dir, "families_collapsed_all_pies.pdf"))
for (family in family_nodes_df[family_nodes_df$tip != T,]$taxon) {
  plot_taxon_collapsed(tree = concat_tree$rooted_phy, nodes_df = family_nodes_df, cf_df = concat_cf, focus_taxon = family, bar_width = bar_width, outfile = file.path(figures_dir, paste0("families_collapsed_", family, ".pdf")))
  if (family == "Rhizopodaceae") height = 20 else height = 10
  plot_taxon_collapsed(tree = concat_tree$rooted_phy, nodes_df = family_nodes_df, cf_df = concat_cf, focus_taxon = family, pies = gcf_pies, bar_width = bar_width, pie_size = 0.04, exclude = TRUE, height = height, outfile = file.path(figures_dir, paste0("families_collapsed_", family, "_pies.pdf")))
  plot_taxon_collapsed(tree = concat_tree$rooted_phy, nodes_df = family_nodes_df, cf_df = concat_cf, focus_taxon = family, support = TRUE, bar_width = bar_width, outfile = file.path(figures_dir, paste0("families_collapsed_", family, "_support.pdf")))}

# Get genus nodes
genus_nodes_df <- get_taxon_nodes(concat_tree$rooted_phy, samples, level = "genus")

# Collapse nodes by genus
bar_width <- 0.1
collapsed_genera <- plot_taxon_collapsed(tree = concat_tree$rooted_phy, nodes_df = genus_nodes_df, cf_df = concat_cf, support = FALSE, bar_width = bar_width, outfile = file.path(figures_dir, "genera_collapsed_all.pdf"))
collapsed_genera <- plot_taxon_collapsed(tree = concat_tree$rooted_phy, nodes_df = genus_nodes_df, cf_df = concat_cf, support = TRUE, bar_width = bar_width, outfile = file.path(figures_dir, "genera_collapsed_all_support.pdf"))
collapsed_genera_pies <- plot_taxon_collapsed(tree = concat_tree$rooted_phy, nodes_df = genus_nodes_df, cf_df = concat_cf, pies = gcf_pies, bar_width = bar_width, pie_size = 0.04, outfile = file.path(figures_dir, "genera_collapsed_all_pies.pdf"))
for (genus in genus_nodes_df[genus_nodes_df$tip != T,]$taxon) {
  plot_taxon_collapsed(tree = concat_tree$rooted_phy, nodes_df = genus_nodes_df, cf_df = concat_cf, focus_taxon = genus, bar_width = bar_width, outfile = file.path(figures_dir, paste0("genera_collapsed_", genus, ".pdf")))
  plot_taxon_collapsed(tree = concat_tree$rooted_phy, nodes_df = genus_nodes_df, cf_df = concat_cf, focus_taxon = genus, pies = gcf_pies, bar_width = bar_width, pie_size = 0.04, exclude = TRUE, outfile = file.path(figures_dir, paste0("genera_collapsed_", genus, "_pies.pdf")))
  plot_taxon_collapsed(tree = concat_tree$rooted_phy, nodes_df = genus_nodes_df, cf_df = concat_cf, support = TRUE, focus_taxon = genus, bar_width = bar_width, outfile = file.path(figures_dir, paste0("genera_collapsed_", genus, "_support.pdf")))}

}
