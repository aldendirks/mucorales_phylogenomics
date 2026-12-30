############################## LOAD LIBRARIES ##################################

library(ape)
library(ggtree)
library(phytools)
library(readxl)
library(tidyverse)


################################# CONFIG #######################################

trim_options <- c("clipkit", "clipkit2", "trimal")
trim <- trim_options[1]
loci_dir <- file.path("phylo", "loci")


############################ HELPER FUNCTIONS ##################################

rename_tips <- function(tree, samples) {
  tree$tip.label <- samples$Tree_Formatted[match(tree$tip.label, samples$Tree_Original)]
  tree
}
root_by_outgroup_mrca <- function(tr, outgroups) {
  
  # Check which outgroups are present
  missing <- setdiff(outgroups, tr$tip.label)
  if (length(missing) > 0 && length(missing) == length(outgroups)) {
    return(NULL)
  } else if (length(missing) > 0) {
    warning("Missing outgroup taxa: ", paste(missing, collapse = ", "))
  }
  
  # Find MRCA of the present outgroup taxa, or the tip for a single outgroup
  present_outgroups <- setdiff(outgroups, missing)
  mrca_node <- if (length(present_outgroups) == 1) {
    match(present_outgroups, tr$tip.label)
  } else {
    ape::getMRCA(tr, present_outgroups)
  }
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
canonical_rooted_topology <- function(tr) {
  
  # Remove branch lengths
  tr$edge.length <- NULL
  
  # Recursive function returning a canonical string for each node
  recurse <- function(node) {
    
    # Tip
    if (node <= length(tr$tip.label)) {
      return(tr$tip.label[node])
    }
    
    # Internal node
    children <- tr$edge[tr$edge[, 1] == node, 2]
    
    # Recursively represent descendants
    child_strings <- vapply(children, recurse, character(1))
    
    # Sort descendants so that left/right orientation is irrelevant
    child_strings <- sort(child_strings)
    
    paste0("(", paste(child_strings, collapse = ","), ")")
  }
  
  # Root node
  root_node <- setdiff(tr$edge[, 1], tr$edge[, 2])[1]
  
  recurse(root_node)
}

################################ LOAD DATA #####################################

# Sample information
samples <- read_excel(file.path("data", "samples.xlsx"))

# Load all locus trees (2919)
loci_trees <- read.tree(file.path(loci_dir, trim, "loci.treefile"))
loci_trees <- purrr::map(loci_trees, rename_tips, samples = samples)
class(loci_trees) <- "multiPhylo" # outputted as list, correct the class
na_counts <- purrr::map_int(loci_trees, ~ sum(is.na(.x$tip.label)))
which(na_counts > 0)
length(loci_trees)


############################## EXPLORE TREES ###################################

# Reroot trees, remove those missing all outgroup taxa (2585)
outgroups <- c("Umbelopsis isabellina GCA_016758905.1", "Umbelopsis nana GCA_054906655.1", "Umbelopsis ramanniana GCA_025399195.1")
trees_rooted <- lapply(loci_trees, root_by_outgroup_mrca, outgroups = outgroups)
trees_rooted <- purrr::compact(trees_rooted)
class(trees_rooted) <- "multiPhylo"
length(trees_rooted)
sum(sapply(trees_rooted, is.rooted))
sum(sapply(trees_rooted, function(tr) {is.monophyletic(tr, outgroups)}))

# Most trees have most taxa (2006 > 93% of all taxa)
all_tips <- Reduce(union, lapply(trees_rooted, `[[`, "tip.label"))
completeness <- sapply(trees_rooted, function(tr) {length(tr$tip.label) / length(all_tips)})
threshold <- 0.93 
trees_filtered <- trees_rooted[completeness >= threshold]
class(trees_filtered) <- "multiPhylo"
length(trees_filtered)
summary(completeness)

# A few taxa are underrepresented in the trees... remove those tips from the trees
tip_counts <- table(unlist(lapply(trees_rooted, `[[`, "tip.label")))
tip_frequency <- data.frame(taxon = names(tip_counts), n_trees = as.numeric(tip_counts)) %>%
  mutate(proportion = n_trees / length(trees_rooted)) %>% arrange(n_trees)
tip_frequency
keep_tips <- tip_frequency %>% filter(proportion >= 0.98) %>% pull(taxon)  
summary(keep_tips)
trees_filtered <- lapply(trees_rooted, function(tr) {
  keep.tip(tr, intersect(tr$tip.label, keep_tips))
})
class(trees_filtered) <- "multiPhylo"

# Then get trees with this subset of tips (1713)
most_tips <- Reduce(union, lapply(trees_filtered, `[[`, "tip.label"))
trees_most_tips <- trees_filtered[sapply(trees_filtered, function(tr) all(most_tips %in% tr$tip.label))]
class(trees_most_tips) <- "multiPhylo"
length(trees_most_tips) 
trees_ladderized <- lapply(trees_most_tips, ladderize)
class(trees_ladderized) <- "multiPhylo"


########################## UNIQUE GENUS TREES ##################################

# Collapse all trees by genus (if genus is monophyletic, else discard tree)

# Map tree tips to genus
tip_genus <- samples |> select(Tree_Formatted, Tax_Genus) |> 
  filter(!is.na(Tree_Formatted), !is.na(Tax_Genus)) |> distinct()

# Collapse all trees by genus
trees_genus <- lapply(trees_rooted, collapse_tree_by_genus, tip_genus = tip_genus)

# Remove trees where at least one genus was not monophyletic (924)
trees_genus <- trees_genus[!sapply(trees_genus, function(x) is.null(x$tree))]
trees_genus <- lapply(trees_genus, `[[`, "tree")
class(trees_genus) <- "multiPhylo"
length(trees_genus)

# Check that all genus-level trees have the same taxa
genus_tip_sets <- lapply(trees_genus, function(x) sort(x$tip.label))
all(vapply(genus_tip_sets[-1], identical, logical(1), genus_tip_sets[[1]]))

# Keep only trees with the full genus set (428)
all_genera <- Reduce(union, lapply(trees_genus, `[[`, "tip.label"))
trees_genus <- trees_genus[sapply(trees_genus, function(tr) all(all_genera %in% tr$tip.label))]
class(trees_genus) <- "multiPhylo"
length(trees_genus)  

# Generate topology ID for every tree
topology_ids <- vapply(trees_genus, canonical_rooted_topology, character(1))

# Number of unique topologies
n_unique_topologies <- length(unique(topology_ids))
n_total_trees <- length(trees_genus)
cat("Total genus-level trees:", n_total_trees, "\n")
cat("Unique genus-level topologies:", n_unique_topologies, "\n")
cat("Proportion unique:", n_unique_topologies / n_total_trees, "\n")
