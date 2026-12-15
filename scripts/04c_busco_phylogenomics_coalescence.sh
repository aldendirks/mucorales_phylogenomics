#!/bin/bash

# BUSCO phylogenomics: coalescence analysis

#SBATCH --job-name=coalescence
#SBATCH --cpus-per-task=16
#SBATCH --mem=400G
#SBATCH --time=1-00:00:00
#SBATCH --array=1-21
#SBATCH --output=/home/dirksa/logs/%x-%j.log
#SBATCH --error=/home/dirksa/logs/%x-%j-E.log

set -euo pipefail

# Activate conda environment
eval "$(conda shell.bash hook)"

# Config
threads="$SLURM_CPUS_PER_TASK"

project_dir="/scr1/users/dirksa/projects/mucorales"
phylo_dir="$project_dir/phylo/run_20260713"

cutoff_values=(33 75 90 95 98 99 100)
trim_strategy=("clipkit" "clipkit2" "trimal")

# Repeat cutoff values every 7 tasks; switch trim strategy every 7-task block.
task_index=$((SLURM_ARRAY_TASK_ID - 1))
cutoff_index=$((task_index % 7))
trim_index=$((task_index / 7))
cutoff=${cutoff_values[$cutoff_index]}
trim=${trim_strategy[$trim_index]}

echo "SLURM_ARRAY_TASK_ID=$SLURM_ARRAY_TASK_ID cutoff=$cutoff trim=$trim"
astral_dir="$phylo_dir/coalescence/$trim-$cutoff"
iqtree_dir="$phylo_dir/concat/$trim-$cutoff"/iqtree
mkdir -p "$astral_dir" && cd "$astral_dir"

###############################################################################

# Collapse branches with bootstrap < 10%
#   It is recommended to contract tree branches with extremely low support values before running ASTRAL
conda activate gotree_env
gotree collapse support -i "$iqtree_dir/subset.loci.treefile" -o "$astral_dir/loci.treefile.collapsed" -t 10

# Get locus trees for just the "good" partitions identified in the IQ-TREE concat analysis and collapse
#   This file ($iqtree_dir/good.subset.loci.treefile) was already generated during the IQ-TREE concatenation analysis... reuse
gotree collapse support -i "$iqtree_dir/good.subset.loci.treefile" -o "$astral_dir/good.loci.treefile.collapsed" -t 10
conda deactivate

# Run ASTRAL-IV
#   Infers a species tree from a set of unrooted single-copy gene trees
#   Incorporates CASTLES-Pro and therefore computes both terminal and internal branch lengths in substitutions-per-site units
#   Correct rooting is strongly recommended to accurately compute branch lengths
#       Only a single rooting is allowed for the species tree... ASTRAL doesn't understand a list of taxa
#   Searching and subsampling:
#       ASTER algorithm first performs R (4 by default) rounds of search and then repeatedly performs 
#           S (4 by default) rounds of subsampling and exploration until no improvement found.
#       If you want to run with more rounds of placement for ensured optimality, then you can run with -r 16 -s 16 or simply -R flag    
#       However, this is only recommended if "when your dataset has no more than 50 species and no more than 500 genes"
conda activate aster_env
astral -i $astral_dir/good.loci.treefile.collapsed \
    -o $astral_dir/astral_species.tree -t $threads \
    2> $astral_dir/astral_species.log
conda deactivate

# Calculate the gene concordance factors
conda activate iqtree3_env
iqtree -t $astral_dir/astral_species.tree --gcf $iqtree_dir/good.subset.loci.treefile --df-tree --cf-verbose --prefix gcf -T $threads

# Calculate the site concordance factors
#   Use only the "good" partitions for site concordance factor calculation
iqtree -te $astral_dir/astral_species.tree -s $iqtree_dir/concat.good.phy -p $iqtree_dir/concat.bad.nex --scfl 100 --prefix scfl -T $threads -blfix -redo
conda deactivate

# Calculate quartet concordance vectors
#   -C: score the full species tree file after `-c` without exploring other topologies (`-r 1 -s 0`)
#   -u 2: output support option (0: no branch or support, 1: length and support only, 2: detailed, 3: freqQuad.csv)
conda activate aster_env
astral -c $astral_dir/astral_species.tree -C -i $astral_dir/good.loci.treefile.collapsed -u 2 -t $threads -o $astral_dir/quartet_concordance.tree 2> $astral_dir/quartet_concordance.log
conda deactivate

# Get branch lengths in coalescence units 
#   DON'T USE SCF VALUES FROM THIS COMMAND, THIS IS JUST A COMMAND TO GET BRANCH LENGTHS IN COALESCENT UNITS
conda activate iqtree3_env
iqtree -te $astral_dir/quartet_concordance.tree -blfix -s $iqtree_dir/concat.good.phy -p $iqtree_dir/concat.bad.nex --scfl 1 --prefix coalescent_bl -T $threads
