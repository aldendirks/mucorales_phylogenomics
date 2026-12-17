############################## LOAD LIBRARIES ##################################

# This code is built from IQ-TREE's "recipe" here:
#   https://iqtree.github.io/doc/recipes/concordance-vector

library(ape)
library(boot)
library(ggplot2)
library(ggtext)
library(ggtree)
library(phytools)
library(readxl)
library(tidyverse)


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
figures_dir <- file.path("figs", "trees", dataset, "concordance_vectors")
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)


############################ HELPER FUNCTIONS ##################################

# Rename tips
rename_tips <- function(tree, samples) {
  tree$tip.label <- samples$Tree_Formatted[match(tree$tip.label, samples$Tree_Original)]
  tree
}

# Reroot tree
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

# Load concat tree and make bootstrap and concordance df
load_tree <- function(tree_file, samples, root_node = NULL, root_edge = 0.01) {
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
    rename(stat_node = 1) |> 
    mutate(old_node = stat_node + 1)
}
build_table <- function(tree, node_map, gcf_file, scf_file, coalescence_file) {
  gcf_df <- read_cf(gcf_file) |> 
    rename(gene_psi1 = gCF, gene_psi1_N = gCF_N, gene_N = gN, gene_psi4 = gDFP, gene_psi4_N = gDFP_N) |> 
    rowwise() |> mutate(gene_psi2 = max(gDF1, gDF2), gene_psi3 = min(gDF1, gDF2), gene_psi2_N = max(gDF1_N, gDF2_N), gene_psi3_N = min(gDF1_N, gDF2_N)) |> 
    ungroup() |> select(old_node, gene_psi1, gene_psi2, gene_psi3, gene_psi4, gene_psi1_N, gene_psi2_N, gene_psi3_N, gene_psi4_N, gene_N)
  scf_df <- read_cf(scf_file) |> 
    rename(site_psi1 = sCF, site_psi1_N = sCF_N, site_N = sN, length_subs_per_site = Length) |>
    mutate(site_psi4 = 0, site_psi4_N = 0) |>
    rowwise() |> mutate(site_psi2 = max(sDF1, sDF2), site_psi3 = min(sDF1, sDF2), site_psi2_N = max(sDF1_N, sDF2_N), site_psi3_N = min(sDF1_N, sDF2_N)) |>
    ungroup() |> select(old_node, site_psi1, site_psi2, site_psi3, site_psi4, site_psi1_N, site_psi2_N, site_psi3_N, site_psi4_N, site_N, length_subs_per_site)
  # The coalescence file is built from ASTRAL annotated tree (with quartet concordance factors)... the site concordance factors are NOT to be used!
  quartet_df <- read_cf(coalescence_file) |>
    rename(length_coalescent = Length) %>%
    mutate(
      quartet_psi1 = round(100 * as.numeric(str_extract(Label, "(?<=q1=)[^;\\]]+")), 2),
      quartet_psi2 = round(100 * pmax(as.numeric(str_extract(Label, "(?<=q2=)[^;\\]]+")), as.numeric(str_extract(Label, "(?<=q3=)[^;\\]]+"))), 2),
      quartet_psi3 = round(100 * pmin(as.numeric(str_extract(Label, "(?<=q2=)[^;\\]]+")), as.numeric(str_extract(Label, "(?<=q3=)[^;\\]]+"))), 2),
      quartet_psi4 = 0,
      quartet_psi1_N = round(as.numeric(str_extract(Label, "(?<=f1=)[^;\\]]+")), 2),
      quartet_psi2_N = round(pmax(as.numeric(str_extract(Label, "(?<=f2=)[^;\\]]+")), as.numeric(str_extract(Label, "(?<=f3=)[^;\\]]+"))), 2),
      quartet_psi3_N = round(pmin(as.numeric(str_extract(Label, "(?<=f2=)[^;\\]]+")), as.numeric(str_extract(Label, "(?<=f3=)[^;\\]]+"))), 2),
      quartet_psi4_N = 0,
      quartet_psi1_pp = round(as.numeric(str_extract(Label, "(?<=pp1=)[^;\\]]+")), 1),
      quartet_psi2_pp = round(pmax(as.numeric(str_extract(Label, "(?<=pp2=)[^;\\]]+")), as.numeric(str_extract(Label, "(?<=pp3=)[^;\\]]+"))), 1),
      quartet_psi3_pp = round(pmin(as.numeric(str_extract(Label, "(?<=pp2=)[^;\\]]+")), as.numeric(str_extract(Label, "(?<=pp3=)[^;\\]]+"))), 1),
      quartet_psi4_pp = 0,
      quartet_N = round(quartet_psi1_N + quartet_psi2_N + quartet_psi3_N, 1)
    ) |> select(old_node, length_coalescent, quartet_psi1, quartet_psi2, quartet_psi3, quartet_psi4, quartet_psi1_N, quartet_psi2_N, quartet_psi3_N, quartet_psi4_N, quartet_psi1_pp, quartet_psi2_pp, quartet_psi3_pp, quartet_psi4_pp, quartet_N)
  bootstrap <- tibble(
    old_node = (length(tree$tip.label) + 1):(length(tree$tip.label) + tree$Nnode),
    bootstrap = as.numeric(tree$node.label)
  )
  df <- node_map |> 
    full_join(bootstrap, by = "old_node") |>
    full_join(gcf_df, by = "old_node") |>
    full_join(scf_df, by = "old_node") |>
    full_join(quartet_df, by = "old_node") |>
    rename(node = new_node)
  df
}

# Identify MRCA nodes
get_taxon_nodes <- function(phy, samples, level = c("family", "genus")) {
  level <- match.arg(level)
  tax_col <- if (level == "family") "Tax_Family" else "Tax_Genus"
  taxon_df <- samples |> select(all_of(tax_col), Tree_Formatted) |>
    filter(!is.na(.data[[tax_col]]), !is.na(Tree_Formatted)) |>
    distinct() |> group_by(.data[[tax_col]]) |> 
    summarise(tips = list(Tree_Formatted), .groups = "drop")
  taxon_nodes <- map_dfr(seq_len(nrow(taxon_df)), function(i) {
    taxon <- taxon_df[[tax_col]][i]
    taxon_tips <- taxon_df$tips[[i]]
    taxon_tips <- intersect(taxon_tips, phy$tip.label)
    if (length(taxon_tips) == 0) {
      return(tibble(taxon = taxon, node = NA_integer_, tip = NA))
    }
    if (length(taxon_tips) == 1) {
      return(tibble(taxon = taxon, node = match(taxon_tips, phy$tip.label), tip = TRUE))
    }
    node <- getMRCA(phy, taxon_tips)
    tibble(taxon = taxon, node = node, tip = FALSE)
  })
  taxon_nodes
}

# Get displayed nodes
get_displayed_nodes <- function(p) {
  
  # All internal nodes in the original tree
  all_nodes <- p$data |> filter(!isTip) |> pull(node)
  
  # Find all collapse attributes
  collapse_attrs <- grep("^collapse_clade_", names(attributes(p)), value = TRUE)
  
  # Get nodes contained within collapsed clades
  collapsed_nodes <- unique(unlist(
    lapply(collapse_attrs, function(x) {
      clade_data <- attr(p, x)
      if (is.null(clade_data)) {
        return(integer(0))
      }
      clade_data$node
    })
  ))
  
  # Get the collapse-node numbers themselves
  collapse_nodes <- as.integer(sub("^collapse_clade_", "", collapse_attrs))
  
  # Remove both the collapsed clades and their artificial collapse nodes
  setdiff(all_nodes, c(collapsed_nodes, collapse_nodes)) |> sort()
}

# Plot tree with collapsed taxa
color_clades <- "grey85"
color_taxa <- "blue"
plot_taxon_collapsed <- function(tree, nodes_df, cf_df = NULL, support = FALSE, nodes = FALSE, exclude = FALSE, min_branch_length = 0.01, focus_taxon = NULL, outfile = NULL, scale = 0.1, height = 10, width = 10, treescale_y = 40, xmax = NULL, bar_width = NULL) {
  
  p <- ggtree(tree) %<+% cf_df + geom_rootedge()
  
  # Add support labels
  node_size <- 3
  if (support) {
    p <- p + 
      geom_nodelab(aes(x = branch, label = round(gene_psi1), subset = gene_psi1 >= 50 & branch.length >= 0.01), size = node_size, nudge_y = 0.5) + 
      geom_nodelab(aes(x = branch, label = round(gene_psi1), subset = gene_psi1 < 50 & branch.length >= 0.01), color = "firebrick1", size = node_size, nudge_y = 0.5) 
  }
  
  # Get nodes to collapse
  nodes_to_collapse <- nodes_df |> filter(!tip)
  if (!is.null(focus_taxon)) {
    nodes_to_collapse <- filter(nodes_to_collapse, taxon != focus_taxon)
  }
  
  # Scale clades to collapse
  for (n in nodes_to_collapse$node)
    p <- scaleClade(p, node = n, scale = scale)
  
  # Collapse clades
  for (n in nodes_to_collapse$node)
    p <- collapse(p, node = n, mode = "mixed", fill = color_clades, alpha = 0.5)
  
  # Internal nodes that are actually visible
  displayed_nodes <- get_displayed_nodes(p)

  # Plot nodes
  if (nodes) {
    p <- p + geom_nodelab(aes(x = branch, label = node), size = 2.5, nudge_y = 0.5)
  }
  
  # Add label
  for (i in seq_len(nrow(nodes_df))) {
    p <- p + geom_cladelab(node = nodes_df$node[i], label = nodes_df$taxon[i], align = FALSE, textcolor = color_taxa)
  }
  
  # Add some padding around tree (more needed on top for large Rhizopodaceae clade)
  if (is.null(xmax)) {
    xmax <- max(p$data$x, na.rm = TRUE) * 1.4
  }
  yrange <- range(p$data$y, na.rm = TRUE)
  p <- p + coord_cartesian(xlim = c(0, xmax), ylim = c(yrange[1] - 3, yrange[2] + 9)) 
  
  # Tree scale
  treescale_y <- yrange[1] - 2
  if (is.null(bar_width)) {
    p <- p + geom_treescale(x = 0, y = treescale_y)
  } else {
    p <- p + geom_treescale(x = 0, y = treescale_y, width = bar_width)
  }
  
  # Save tree
  if (!is.null(outfile)) ggsave(outfile, p, height = height, width = width)
  
  # Return plot + displayed nodes
  list(plot = p, displayed_nodes = displayed_nodes)
}

# Concordance confidence intervals 
bootstrap_ci_counts <- function(counts) {
  
  total_counts <- sum(counts)
  if (total_counts == 0) {
    return(tibble(
      lower_ci_count = rep(NA_real_, length(counts)),
      upper_ci_count = rep(NA_real_, length(counts))
    ))
  }
  
  counts_rounded <- round(counts)
  if (sum(counts_rounded) == 0) {
    return(tibble(
      lower_ci_count = rep(NA_real_, length(counts)),
      upper_ci_count = rep(NA_real_, length(counts))
    ))
  }
  
  # Make a vector of integers 1, 2, 3 and 4 for the 4 psi's
  # We round the numbers because some estimates of CFs are not integers
  # This rounding can create flat values... probably only an issue with a small set of branches
  data <- rep(seq_along(counts), round(counts))
  
  count_func <- function(data, indices) {
    sample_data <- data[indices]
    sapply(seq_along(counts), function(x) sum(sample_data == x))
  }
  
  # Perform bootstrap
  results <- boot(data, statistic = count_func, R = 1000)
  
  # Calculate 95% confidence intervals for each category
  tibble(
    lower_ci_count = apply(results$t, 2, quantile, probs = 0.025),
    upper_ci_count = apply(results$t, 2, quantile, probs = 0.975)
  )
}

# Create the concordance vectors heat map with confidence intervals
create_heatmap <- function(branch_id, conc_vectors) {
  
  # Filter and select data based on branch ID
  clade_data <- conc_vectors |> filter(node == branch_id) |>
    select(gene_psi1, gene_psi2, gene_psi3, gene_psi4, 
           site_psi1, site_psi2, site_psi3, site_psi4,
           quartet_psi1, quartet_psi2, quartet_psi3, quartet_psi4,
           gene_psi1_N, gene_psi2_N, gene_psi3_N, gene_psi4_N, 
           site_psi1_N, site_psi2_N, site_psi3_N, site_psi4_N,
           quartet_psi1_N, quartet_psi2_N, quartet_psi3_N, quartet_psi4_N)
  
  # Exit if any values are NA
  if (any(is.na(clade_data))) {
    message("Node ", branch_id, " contains NA values. Skipping heatmap.")
    return(NULL)
  }
  
  # Reshape data from wide to long format for percents
  long_data <- clade_data |> select(-ends_with("_N")) |>
    pivot_longer(cols = everything(), names_to = "type_psi", values_to = "value") |>
    separate(type_psi, into = c("type", "psi"), sep = "_psi") |>
    mutate(type = factor(type, levels = c("quartet", "site", "gene")))

  # Reshape data from wide to long format for counts
  long_data_N <- clade_data |> select(ends_with("_N")) |>
    pivot_longer(cols = everything(), names_to = "type_psi_N", values_to = "count") |>
    separate(type_psi_N, into = c("type", "psi_N"), sep = "_psi") |>
    mutate(type = factor(type, levels = c("quartet", "site", "gene")))

  # Calculate bootstrap 95% CIs on the concordance vectors
  long_data_N <- long_data_N |> group_by(type) |>
    group_modify(~ {
      counts <- .x$count
      total_counts <- sum(counts)
      ci <- bootstrap_ci_counts(counts)
      ci <- ci |> mutate(lower_CI = (lower_ci_count / total_counts) * 100, 
                         upper_CI = (upper_ci_count / total_counts) * 100,
                         total_counts = total_counts)
      .x <- .x |> bind_cols(ci)
      return(.x)
    }) |> ungroup()
  
  # Add bootstrap CIs to the long_data table in percentage terms
  long_data <- long_data |> mutate(psi = paste0(psi, "_N")) |>
    left_join(long_data_N |> select(type, psi_N, lower_CI, upper_CI, total_counts), by = c("type", "psi" = "psi_N")) |>
    mutate(psi = str_replace(psi, "_N", ""),
           main_label = scales::number(value, accuracy = 0.1),
           ci_label = if_else(!is.na(lower_CI) & !is.na(upper_CI), 
                              paste0("(", scales::number(lower_CI, accuracy = 0.1), ", ",
                                     scales::number(upper_CI, accuracy = 0.1), ")"), NA_character_))        
  
  # Generate y-axis labels only for types with valid data
  y_labels <- long_data |> select(type, total_counts) |> distinct() |>
    mutate(y_label = paste0(type, "<br><span style='font-size:8pt;'>(n=", total_counts, ")</span>")) |>
    arrange(factor(type, levels = c("quartet", "site", "gene"))) |> pull(y_label)

  # Generate the heatmap
  plot <- ggplot(long_data, aes(x = psi, y = type, fill = value)) +
    geom_tile(color = "white") + # Add tiles with white borders
    geom_text(aes(label = main_label), color = "black", size = 6, vjust = -0.5) + # Add main number text labels
    geom_text(aes(label = ci_label), color = "black", size = 3, vjust = 1.5) + # Add CI text labels
    scale_fill_gradient(low = "white", high = "red", limits = c(0, 100), name = "proportion") + # Color gradient
    scale_x_discrete(position = 'top', labels = c(bquote(Psi[1]), bquote(Psi[2]), bquote(Psi[3]), bquote(Psi[4]))) +
    scale_y_discrete(labels = y_labels) +
    theme_minimal() + # Minimal theme
    ggtitle(paste("Concordance factors for branch ID", branch_id), subtitle = "Values are percentages, numbers in brackets are bootstrap 95% CIs") +
    theme(
      plot.title = element_text(size = 24),
      axis.title = element_blank(), # Remove axis titles
      axis.text.y = element_markdown(size = 16), # Use element_markdown for y-axis labels
      axis.text.y.left = element_markdown(size = 16), # Required to overwrite priority LEFT axis.text.y property
      axis.text.x = element_text(size = 16), # Increase x-axis text size
      axis.ticks = element_blank(),
      axis.line = element_blank(),
      line = element_blank(),
      legend.position = "bottom" # Place legend at the bottom
    ) +
    guides(fill = guide_colourbar(
      title = "Concordance or Discordance factor (%)",
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(8, "cm"),
      barheight = unit(0.5, "cm"),
      label.position = "bottom",
      label.theme = element_text(size = 14),
      ticks.colour = "black"
    ))
  
  output_data <- long_data |> select(type, psi, value, lower_CI, upper_CI)
  
  return(list(plot = plot, data = output_data, long_data = long_data, long_data_N = long_data_N))
}


################################ LOAD DATA #####################################

# Sample information
samples <- read_excel(file.path("data", "samples.xlsx"))

# Load tree
root_node <- 542
concat_tree <- load_tree(file.path(concat_dir, "concat.treefile"), samples, root_node = root_node)
concat_cf <- build_table(tree = concat_tree$phy, gcf_file = file.path(concat_dir, "good_gconcord.cf.stat"), scf_file = file.path(concat_dir, "good_sconcord.cf.stat"), coalescence_file = file.path(concat_dir, "coalescent_bl.cf.stat"), node_map = concat_tree$node_map)

# Write to CSV
write_csv(concat_cf, file.path(concat_dir, "concordance_vectors.csv"))


################################## PLOTS #######################################

# Create concordance vector heatmaps
genus_nodes_df <- get_taxon_nodes(concat_tree$rooted_phy, samples, level = "genus")
bar_width <- 0.1
collapsed_genera <- plot_taxon_collapsed(tree = concat_tree$rooted_phy, nodes_df = genus_nodes_df, cf_df = concat_cf, support = TRUE, bar_width = bar_width, outfile = file.path(figures_dir, "concordance_vectors_genera.pdf"))
collapsed_genera <- plot_taxon_collapsed(tree = concat_tree$rooted_phy, nodes_df = genus_nodes_df, cf_df = concat_cf, nodes = TRUE, bar_width = bar_width, outfile = file.path(figures_dir, "concordance_vectors_genera_nodes.pdf"))
for (node in concat_cf$node) {
  branch_id <- node
  output <- create_heatmap(branch_id, concat_cf)
  if (is.null(output)) {next}
  pdf_filename <- paste0("concordance_table_", branch_id, ".pdf")
  ggsave(file.path(figures_dir, pdf_filename), plot = output$plot, width = 8, height = 5)
  csv_filename <- paste0("concordance_table_", branch_id, ".csv")
  write_csv(output$data, file.path(figures_dir, csv_filename))
}

}
