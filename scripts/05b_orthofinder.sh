#!/bin/bash

# Run OrthoFinder for orthologous group inference on Mucorales proteomes

#SBATCH --job-name=orthofinder
#SBATCH --cpus-per-task=64
#SBATCH --mem=50G
#SBATCH --time=2-00:00:00
#SBATCH --output=/home/dirksa/logs/%x-%j.log
#SBATCH --error=/home/dirksa/logs/%x-%j-E.log

# seff on 278 proteomes 
#   requested: 64 CPUs, 100G mem, 5 days, 
#   utilized: 64.96% CPU, 44.43% mem, 1-05:49:53 time

# Changed to 64 CPUs, 50 G mem, 2 days time 

set -euo pipefail

# Activate conda environment
eval "$(conda shell.bash hook)"
conda activate of3_env

# Config
threads=$SLURM_CPUS_PER_TASK
project_dir="/scr1/users/dirksa/projects/mucorales"
anno_dir="$project_dir/anno"
fun_dir="$anno_dir/funannotate"
of_dir="$anno_dir/orthofinder"
proteomes_dir="$anno_dir/orthofinder/proteomes"

# Get all proteomes in one dir
mkdir -p $proteomes_dir/all && cd $proteomes_dir/all
ls $fun_dir/*/fun_out/predict_results/*.proteins.fa | while read -r file
do
    sample=$(basename "$file" .proteins.fa)
    # Rewrite headers: ">FUN_000001-T1 FUN_000001" -> ">$sample_FUN_000001"
    sed -E "s/^>[^[:space:]]+-T1[[:space:]]+/>${sample}_/" "$file" > "$proteomes_dir/all/$sample.fa"
done

# Subset proteomes used in phylogenomic analysis (single-copy BUSCOs > 80% = 278)
mkdir -p $proteomes_dir/subset_278 && cd $proteomes_dir/subset_278
for dir in /scr1/users/dirksa/mucorales/phylo/busco-phylogenomics/20260713-GCA/busco/*
do
    sample=$(basename "$dir")
    if [[ $sample =~ ^F[0-9]{4} ]]; then
        :
    else
        sample=$(printf '%s' "$sample" | sed -E 's/^(GCA_[0-9]+\.[0-9]+)_.*/\1/')
    fi
    source_file=$(find "$proteomes_dir/all" -maxdepth 1 -type f -name "*${sample}*.fa" | sort | head -n 1)
    if [[ -z $source_file ]]; then
        echo "No proteome found for $sample" >&2
    fi
    ln -sf "$source_file" "$proteomes_dir/subset_278/$(basename "$source_file")"
done

# All proteomes present

# Set ulimit
ulimit -n 5000
ulimit -Hn
ulimit -Sn

# Run orthofinder
#   The default output dir is 'OrthoFinder' within the -f dir
#   The output dir can't exist already. It is populated with additional subdirs. 
#   I initially tried running with IQ-TREE but too slow, use defaults
cd $out_dir
# orthofinder -f $proteomes_dir/all -o $out_dir/orthofinder_results_20260618_FINAL -n All -t $threads -fd 4096,4096
#orthofinder -f $proteomes_dir/subset_290 -o $out_dir/orthofinder_results_20260626_SUBSET -n All -t $threads -fd 4096,4096
orthofinder -f $proteomes_dir/subset_278 -o $out_dir/orthofinder_results_20260725_SUBSET -n All -t $threads -fd 4096,4096
mv $out_dir/orthofinder_results_20260725_SUBSET/Results_All $out_dir/results/subset_278

# Get single-copy orthologs
scripts="/home/dirksa/projects/mucorales/scripts"
ofdir="$project_dir/orthofinder/results/subset_278"
cd "$ofdir"
for n in 278 250 200 150 100 91 50 27 4 1
do
    $scripts/orthofinder_parse_singlecopy.sh \
        "$ofdir/Orthogroups/Orthogroups.tsv" "$n" \
        "$ofdir/orthogroups_single-copy_min${n}.tsv" \
        "$ofdir/orthogroups_single-copy_min${n}.txt"
    cut -f 1 "$ofdir/orthogroups_single-copy_min${n}.tsv" | tail -n +2 > "$ofdir/orthogroups_single-copy_min${n}_OGs.txt"
    echo
done
wc -l $ofdir/orthogroups_single-copy_min*_OGs.txt

# Conduct phylogenomic analyses on these inclusion thresholds: 
#   278 (100%): 11
#   250 (90%): 153
#   91 (33%): 435
#   27 (10%): 1390
#   4 (1%): 8409