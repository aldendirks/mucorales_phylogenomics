#!/bin/bash

#SBATCH --job-name=comone
#SBATCH --cpus-per-task=64
#SBATCH --mem=500G
#SBATCH --time=1-00:00:00
#SBATCH --array=1-21%7
#SBATCH --output=/home/dirksa/logs/%x-%j.log
#SBATCH --error=/home/dirksa/logs/%x-%j-E.log

# Needs about 30 days wall-clock time limit
# Set to 1 day for just concordance vectors analysis

set -euo pipefail

# Activate conda environment
eval "$(conda shell.bash hook)"
conda activate busco-phylogenomics_env

# Define variables
threads="$SLURM_CPUS_PER_TASK"
out="/scr1/users/dirksa/mucorales/phylo/busco-phylogenomics/20260713-GCA"
aln_clipkit="$out/alignments/aln_clipkit"
aln_clipkit2="$out/alignments/aln_clipkit2"
aln_trimal="$out/alignments/aln_trimal"
cutoff_values=(33 75 90 95 98 99 100)
trim_strategy=("clipkit" "clipkit2" "trimal")
# Repeat cutoff values every 7 tasks; switch trim strategy every 7-task block.
task_index=$((SLURM_ARRAY_TASK_ID - 1))
cutoff_index=$((task_index % 7))
trim_index=$((task_index / 7))
cutoff=${cutoff_values[$cutoff_index]}
trim=${trim_strategy[$trim_index]}
echo "SLURM_ARRAY_TASK_ID=$SLURM_ARRAY_TASK_ID cutoff=$cutoff trim=$trim"
outdir="$out/concat/$trim-$cutoff"
mkdir -p "$outdir/aln" "$outdir/iqtree" && cd "$outdir/iqtree"

# Soft link the alignments to the iqtree directory based on cutoff value
awk -v cutoff="$cutoff" '
    $3 ~ /^[0-9]+(\.[0-9]+)?$/ && $3 >= cutoff {
        print $1
    }
' "$out/count.log" | grep "at" > "$outdir/busco_ids.txt"
while read -r busco_id
do
    link_path="$outdir/aln/$busco_id.aln"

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
done < "$outdir/busco_ids.txt"

# Rewrite partition file
partition_file="$out/loci/$trim/loci.best_model.nex"
subset_partition_file="$outdir/iqtree/subset.best_model.nex"
python ~/projects/mucorales/scripts/generate_subset_partition.py \
    "$partition_file" "$outdir/busco_ids.txt" "$outdir/aln" "$subset_partition_file"

# Get locus trees from the previous full loci run
trees="$out/loci/$trim/loci.treefile"
python ~/projects/mucorales/scripts/subset_loci_treefile.py \
    "$trees" "$partition_file" "$outdir/busco_ids.txt" "$outdir/iqtree/subset.loci.treefile"

# Infer a species tree with 1000 ultrafast bootstraps and an edge-linked partition model
#   -p (partition file) runs a partitioned analysis (edge-linked, unequal rates across partitions)
#       -q and -Q are other partition options, but IQ-TREE recommends -p, -q is unrealistic and -Q is computationally intensive
#       -s (sequence file) concatenates all the BUSCOs into a single alignment and does not run a partitioned analysis
#   -msub nuclear tests more models than what I specified in -mset
#   -m looks for a 
# Also, test phylogenetic assumptions (see https://iqtree.github.io/doc/Assessing-Phylogenetic-Assumptions)
#   --symtest-remove-bad removes partitions that fail the symmetry test and infers a tree from the "good" partitions only
#   Assumptions tested:
#       stationarity: amino acid frequencies remain constant over time
#       homogeneity: substitution rates remain constant over time
#   Assumptions not tested:
#       reversibility: substitutions are equally likely in both directions (e.g., A->C and C->A have the same rate)
iqtree -p "$subset_partition_file" --symtest-remove-bad -B 1000 -msub nuclear --prefix concat -T "$threads"

# Calculate gene and site concordance factors
iqtree -t concat.treefile --gcf subset.loci.treefile --df-tree --cf-verbose --prefix gconcord -T "$threads"
iqtree -te concat.treefile -p "$subset_partition_file" --scfl 1000 --prefix sconcord -T "$threads" -blfix

# Redo gene and site concordance factors based on "good" partitions only 
#   For site concordance, the "good" partitions nexus file has coordinates rather than file paths. So the alignment file needs to be explicitly included. 
#   gCF calculation is fast!
#   sCF calculation is much slower.
good_nexus="$out/concat/$trim-$cutoff/iqtree/concat.bad.nex"
grep "charset" "$good_nexus" | grep -o "[0-9]*at[0-9]*" > "$outdir/iqtree/good_partitions.txt"
python ~/projects/mucorales/scripts/subset_loci_treefile.py \
    "$trees" "$partition_file" "$outdir/iqtree/good_partitions.txt" "$outdir/iqtree/good.subset.loci.treefile"
iqtree -t concat.treefile --gcf good.subset.loci.treefile --df-tree --cf-verbose --prefix good_gconcord -T "$threads"
iqtree -te concat.treefile -s concat.good.phy -p "$good_nexus" --scfl 1000 --prefix good_sconcord -T "$threads" -blfix

# Calculate quartet concordance factors and coalescent branch lengths
#   ASTRAL scores the fixed concatenation-tree topology (-c) using the gene trees (-i). 
#   The resulting tree retains the supplied topology and contains ASTRAL branch lengths in coalescent units.
conda deactivate
conda activate aster_env
astral -C -u 2 -i good.subset.loci.treefile -c concat.treefile -o quartet_concordance.tree -t "$threads" 2> quartet_concordance.log

# Get coalescent branch lengths
#   Dummy analysis – the only point of this is to get the coalescent branch lengths from the ASTRAL analysis in a conveniently formatted table with IQ-TREE branch IDs
conda deactivate
conda activate iqtree3_env
iqtree -te quartet_concordance.tree -blfix -s concat.good.phy -p "$good_nexus" --scfl 1 --prefix coalescent_bl -T "$threads"
