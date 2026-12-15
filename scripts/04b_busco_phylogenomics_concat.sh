#!/bin/bash

# BUSCO phylogenomics: concatenation analysis

#SBATCH --job-name=concat
#SBATCH --cpus-per-task=64
#SBATCH --mem=500G
#SBATCH --time=30-00:00:00
#SBATCH --array=1-21%7
#SBATCH --output=/home/dirksa/logs/%x-%j.log
#SBATCH --error=/home/dirksa/logs/%x-%j-E.log

# Needs about 30 days wall-clock time limit
# Set to 1 day for just concordance vectors analysis

set -euo pipefail

# Activate conda environment
eval "$(conda shell.bash hook)"
conda activate busco-phylogenomics_env

# Config
threads="$SLURM_CPUS_PER_TASK"

project_dir="/scr1/users/dirksa/projects/mucorales"
phylo_dir="$project_dir/phylo/run_20260713"

aln_clipkit="$phylo_dir/alignments/aln_clipkit"
aln_clipkit2="$phylo_dir/alignments/aln_clipkit2"
aln_trimal="$phylo_dir/alignments/aln_trimal"

cutoff_values=(33 75 90 95 98 99 100)
trim_strategy=("clipkit" "clipkit2" "trimal")

# Repeat cutoff values every 7 tasks; switch trim strategy every 7-task block.
task_index=$((SLURM_ARRAY_TASK_ID - 1))
cutoff_index=$((task_index % 7))
trim_index=$((task_index / 7))
cutoff=${cutoff_values[$cutoff_index]}
trim=${trim_strategy[$trim_index]}

echo "SLURM_ARRAY_TASK_ID=$SLURM_ARRAY_TASK_ID cutoff=$cutoff trim=$trim"
results_dir="$phylo_dir/concat/$trim-$cutoff"
mkdir -p "$results_dir/aln" "$results_dir/iqtree" && cd "$results_dir/iqtree"

###############################################################################

# Soft link the alignments to the iqtree directory based on cutoff value
awk -v cutoff="$cutoff" '
    $3 ~ /^[0-9]+(\.[0-9]+)?$/ && $3 >= cutoff {
        print $1
    }
' "$phylo_dir/count.log" | grep "at" > "$results_dir/busco_ids.txt"
while read -r busco_id
do
    link_path="$results_dir/aln/$busco_id.aln"

    # Check if the softlink already exists (-e) and if it is a symbolic link (-L)
    if [[ -e "$link_path" || -L "$link_path" ]]; then
        continue
    fi

    if [[ $trim == "clipkit" ]]; then
        ln -s "$aln_clipkit/$busco_id.clipkit.aln" "$link_path"
    elif [[ $trim == "clipkit2" ]]; then
        ln -s "$aln_clipkit2/$busco_id.clipkit.aln" "$link_path"
    elif [[ $trim == "trimal" ]]; then
        ln -s "$aln_trimal/$busco_id.trimmed.aln" "$link_path"
    fi
done < "$results_dir/busco_ids.txt"

# Rewrite partition file
#   Arguments: Nexus IQ-TREE best model file, busco IDs file, output alignment directory, output subsetted partition file
partition_file="$phylo_dir/loci/$trim/loci.best_model.nex"
subset_partition_file="$results_dir/iqtree/subset.best_model.nex"
python generate_subset_partition.py "$partition_file" "$results_dir/busco_ids.txt" "$results_dir/aln" "$subset_partition_file"

# Get subset of locus trees corresponding to the BUSCOs that passed the cutoff
#   Arguments: full locus treefile, full locus partition file, busco IDs file, output subsetted locus treefile
trees="$phylo_dir/loci/$trim/loci.treefile"
python subset_loci_treefile.py "$trees" "$partition_file" "$results_dir/busco_ids.txt" "$results_dir/iqtree/subset.loci.treefile"

###############################################################################

# Infer a species tree with 1000 ultrafast bootstraps and an edge-linked partition model
#   -p (partition file) runs a partitioned analysis (edge-linked, unequal rates across partitions)
#       -q and -Q are other partition options, but IQ-TREE recommends -p, -q is unrealistic and -Q is computationally intensive
#       -s (sequence file) concatenates all the BUSCOs into a single alignment and does not run a partitioned analysis
#   -msub nuclear tests more models than what I specified in -mset
# Also, test phylogenetic assumptions (see https://iqtree.github.io/doc/Assessing-Phylogenetic-Assumptions)
#   --symtest-remove-bad removes partitions that fail the symmetry test and infers a tree from the "good" partitions only
#   Assumptions tested:
#       stationarity: amino acid frequencies remain constant over time
#       homogeneity: substitution rates remain constant over time
#   Assumptions NOT tested:
#       reversibility: substitutions are equally likely in both directions (e.g., A->C and C->A have the same rate)
iqtree -p "$subset_partition_file" --symtest-remove-bad -B 1000 -msub nuclear --prefix concat -T "$threads"

# Calculate gene and site concordance factors
iqtree -t concat.treefile --gcf subset.loci.treefile --df-tree --cf-verbose --prefix gconcord -T "$threads"
iqtree -te concat.treefile -p "$subset_partition_file" --scfl 1000 --prefix sconcord -T "$threads" -blfix

# Redo gene and site concordance factors based on "good" partitions only 
#   For site concordance, the "good" partitions nexus file has coordinates rather than file paths. So the alignment file needs to be explicitly included. 
#   gCF calculation is fast!
#   sCF calculation is much slower.
good_nexus="$results_dir/concat/$trim-$cutoff/iqtree/concat.bad.nex"
grep "charset" "$good_nexus" | grep -o "[0-9]*at[0-9]*" > "$results_dir/iqtree/good_partitions.txt"
python subset_loci_treefile.py "$trees" "$partition_file" "$results_dir/iqtree/good_partitions.txt" "$results_dir/iqtree/good.subset.loci.treefile"
iqtree -t concat.treefile --gcf "$results_dir/iqtree/good.subset.loci.treefile" --df-tree --cf-verbose --prefix good_gconcord -T "$threads"
iqtree -te concat.treefile -s concat.good.phy -p "$good_nexus" --scfl 1000 --prefix good_sconcord -T "$threads" -blfix

# Calculate quartet concordance factors and coalescent branch lengths
#   ASTRAL scores the fixed concatenation-tree topology (-c) using the gene trees (-i). 
#   The resulting tree retains the supplied topology and contains ASTRAL branch lengths in coalescent units.
conda deactivate
conda activate aster_env
astral -C -u 2 -i good.subset.loci.treefile -c concat.treefile -o quartet_concordance.tree -t "$threads" 2> quartet_concordance.log

# Get branch lengths in coalescence units 
#   DON'T USE SCF VALUES FROM THIS COMMAND, THIS IS JUST A COMMAND TO GET BRANCH LENGTHS IN COALESCENT UNITS
conda deactivate
conda activate iqtree3_env
iqtree -te quartet_concordance.tree -blfix -s concat.good.phy -p "$good_nexus" --scfl 1 --prefix coalescent_bl -T "$threads"
