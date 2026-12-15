#!/bin/bash

#SBATCH --job-name=astral
#SBATCH --cpus-per-task=16
#SBATCH --mem=400G
#SBATCH --time=1-00:00:00
#SBATCH --array=1-21
#SBATCH --output=/home/dirksa/logs/%x-%j.log
#SBATCH --error=/home/dirksa/logs/%x-%j-E.log

set -euo pipefail

# Optionally run in terminal
#srun --cpus-per-task=1 --mem=400G --pty bash

# Activate conda environment
eval "$(conda shell.bash hook)"

# Define variables
threads="$SLURM_CPUS_PER_TASK"
out="/scr1/users/dirksa/projects/mucorales/phylo/busco-phylogenomics/20260713-GCA"
cutoff_values=(33 75 90 95 98 99 100)
trim_strategy=("clipkit" "clipkit2" "trimal")
# Repeat cutoff values every 7 tasks; switch trim strategy every 7-task block.
task_index=$((SLURM_ARRAY_TASK_ID - 1))
cutoff_index=$((task_index % 7))
trim_index=$((task_index / 7))
cutoff=${cutoff_values[$cutoff_index]}
trim=${trim_strategy[$trim_index]}
echo "SLURM_ARRAY_TASK_ID=$SLURM_ARRAY_TASK_ID cutoff=$cutoff trim=$trim"
astral_dir="$out/coalescence/$trim-$cutoff"
iqtree_dir="$out/concat/$trim-$cutoff"/iqtree
mkdir -p "$astral_dir" && cd "$astral_dir"

# Get locus trees from the previous full loci run
trees="$out/loci/$trim/loci.treefile"
partition_file="$out/loci/$trim/loci.best_model.nex"
busco_ids="$out/concat/$trim-$cutoff/busco_ids.txt"
# python ~/projects/mucorales/scripts/subset_loci_treefile.py \
#     "$trees" "$partition_file" "$busco_ids" "$astral_dir/subset.loci.treefile"

# Collapse branches with bootstrap < 10%
#   It is recommended to contract tree branches with extremely low support values before running ASTRAL
conda activate gotree_env
gotree collapse support -i $astral_dir/subset.loci.treefile -o $astral_dir/loci.treefile.collapsed -t 10

# Get locus trees for just the "good" partitions identified in the IQ-TREE concat analysis and collapse
#   This file ($iqtree_dir/good.subset.loci.treefile) was already generated during the IQ-TREE concatenation analysis... reuse
gotree collapse support -i $iqtree_dir/good.subset.loci.treefile -o $astral_dir/good.loci.treefile.collapsed -t 10
conda deactivate

# Run ASTRAL-IV
#   Infers a species tree from a set of unrooted single-copy gene trees
#   Incorporates CASTLES-Pro and therefore computes both terminal and internal branch lengths in substitutions-per-site units
#   Correct rooting is strongly recommended to accurately compute branch lengths
#       If I remember correctly, only a single rooting is allowed for the species tree... ASTRAL doesn't understand a list of taxa.
#   Searching and subsampling:
#       ASTER algorithm first performs R (4 by default) rounds of search and then repeatedly performs S (4 by default) rounds of subsampling and exploration until no improvement found.
#       If you want to run with more rounds of placement for ensured optimality, then you can run with -r 16 -s 16 or simply -R flag    
#       However, this is only recommended if "when your dataset has no more than 50 species and no more than 500 genes"
conda activate aster_env
# printf '%s\n' \
#     GCA_025399195.1_Umbra1_genomic \
#     GCA_054906655.1_Umbelopsis_nana_v._1.0_genomic \
#     GCA_016758905.1_ASM1675890v1_genomic > $astral_dir/root_file.txt
# astral -i $astral_dir/loci.treefile.collapsed \
#     -o $astral_dir/astral_species.tree \
#     -R --root $astral_dir/root_file.txt -t $threads \
#     2> $astral_dir/astral_species.log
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
#astral -c $astral_dir/astral_species.tree -C -i $astral_dir/good.loci.treefile.collapsed -u 2 -t $threads -o $astral_dir/astral_species_annotated.tree 2> $astral_dir/astral_species_annotated.log
astral -c $astral_dir/astral_species.tree -C -i $astral_dir/good.loci.treefile.collapsed -u 2 -t $threads -o $astral_dir/quartet_concordance.tree 2> $astral_dir/quartet_concordance.log
conda deactivate

# Get branch lengths in coalescence units 
#   DON'T USE SCF VALUES FROM THIS COMMAND, THIS IS JUST A COMMAND TO GET BRANCH LENGTHS IN COALESCENT UNITS
conda activate iqtree3_env
#iqtree -te $astral_dir/astral_species_annotated.tree -blfix -s $iqtree_dir/concat.good.phy -p $iqtree_dir/concat.bad.nex --scfl 1 --prefix coalescent_bl -T $threads
iqtree -te $astral_dir/quartet_concordance.tree -blfix -s $iqtree_dir/concat.good.phy -p $iqtree_dir/concat.bad.nex --scfl 1 --prefix coalescent_bl -T $threads


############################################################################################################

# # Total number of files
# out="/scr1/users/dirksa/mucorales/phylo/busco-phylogenomics/20260713-GCA"
# for trim in "${trim_strategy[@]}"; do
#     for cutoff in "${cutoff_values[@]}"; do
#         astral_dir="$out/coalescence/$trim-$cutoff"
#         echo "Processing trim strategy: $trim, cutoff: $cutoff"
#         files_number=$(ls $astral_dir | wc -l)
#         echo "Total number of files: $files_number"
#     done
# done

# # Monitor progress
# #   All files good up to site concordance factors (processed gene trees = just good subset)
# out="/scr1/users/dirksa/mucorales/phylo/busco-phylogenomics/20260713-GCA"
# for trim in "${trim_strategy[@]}"; do
#     for cutoff in "${cutoff_values[@]}"; do
#         astral_dir="$out/coalescence/$trim-$cutoff"
#         echo "Processing trim strategy: $trim, cutoff: $cutoff"
#         collapsed_gene_trees=$(cat $astral_dir/good.loci.treefile.collapsed | wc -l) 
#         astral_gene_trees=$(grep "#Genetrees:" $astral_dir/astral_species.log | grep -o "[0-9]*")
#         astral_annotated_gene_trees=$(grep "#Genetrees:" $astral_dir/astral_species_annotated.log | grep -o "[0-9]*")
#         if [ $collapsed_gene_trees -ne $astral_gene_trees ]; then
#             echo "Warning: Number of collapsed gene trees does not match number of astral gene trees"
#         fi
#         if [ $collapsed_gene_trees -ne $astral_annotated_gene_trees ]; then
#             echo "Warning: Number of collapsed gene trees does not match number of astral annotated gene trees"
#         fi
#     done 
# done

# # Number of site concordance files
# #   A number of the SCF runs crashed 
# out="/scr1/users/dirksa/mucorales/phylo/busco-phylogenomics/20260713-GCA"
# for trim in "${trim_strategy[@]}"; do
#     for cutoff in "${cutoff_values[@]}"; do
#         astral_dir="$out/coalescence/$trim-$cutoff"
#         echo "Processing trim strategy: $trim, cutoff: $cutoff"
#         num_scfl_files=$(ls $astral_dir/scfl* | grep -v "uniqueseq.phy" | wc -l)
#         echo "Number of site concordance files: $num_scfl_files"
#         echo ""
#         if [ $(tail -n 1 $astral_dir/scfl.log | grep -c "ERROR") -gt 0 ]; then
#             echo "SCF run crashed"
#             tail $astral_dir/scfl.log
#             #rm $astral_dir/scfl*
#         fi
#         echo ""
#         echo ""
#         echo ""
#     done 
# done

# # Delete files
# out="/scr1/users/dirksa/mucorales/phylo/busco-phylogenomics/20260713-GCA"
# for trim in "${trim_strategy[@]}"; do
#     for cutoff in "${cutoff_values[@]}"; do
#         astral_dir="$out/coalescence/$trim-$cutoff"
#         cd $astral_dir
#         # rm good_astral_species_annotated.*
#         # rm good_astral_species.* 
#         # rm good.subset.loci.treefile
#         rm root_file.txt
#     done 
# done
