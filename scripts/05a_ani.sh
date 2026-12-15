#!/bin/bash

#SBATCH --job-name=fastani
#SBATCH --cpus-per-task=32
#SBATCH --mem=100G
#SBATCH --time=5-00:00:00
#SBATCH --output=/home/dirksa/logs/%x-%j.log
#SBATCH --error=/home/dirksa/logs/%x-%j-E.log

# Activate conda environment
eval "$(conda shell.bash hook)"
conda activate fastani_env

# Define variables
threads=$SLURM_CPUS_PER_TASK
outdir="/scr1/users/dirksa/mucorales/ani"
mkdir -p $outdir/genomes && cd $outdir
fun_dir="/scr1/users/dirksa/mucorales/funannotate"
genomes_list="$outdir/fastani_genomes.txt"
>$genomes_list

# Get all genomes in one dir
mkdir -p $outdir/genomes
ls $fun_dir/*/fun_out/predict_results/*.scaffolds.fa | while read -r file
do
    sample=$(basename "$file" .scaffolds.fa)
    # Rewrite headers: ">FUN_000001-T1 FUN_000001" -> ">$sample_FUN_000001"
    sed -E "s/^>[^[:space:]]+-T1[[:space:]]+/>${sample}_/" "$file" > "$outdir/genomes/$sample.fa"
done

# Add subset of genomes to the list for fastANI (single-copy BUSCOs > 80% = 278)
for dir in /scr1/users/dirksa/mucorales/phylo/busco-phylogenomics/20260713-GCA/busco/*
do
    sample=$(basename "$dir")
    if [[ $sample =~ ^F[0-9]{4} ]]; then
        :
    else
        sample=$(printf '%s' "$sample" | sed -E 's/^(GCA_[0-9]+\.[0-9]+)_.*/\1/')
    fi
    source_file=$(find "$outdir/genomes" -maxdepth 1 -type f -name "*${sample}*.fa" | sort | head -n 1)
    if [[ -z $source_file ]]; then
        echo "No genome found for $sample" >&2
    fi
    echo "$source_file" >> $genomes_list
done

# It needs more than one thread, but there seems to be an error with more than one thread
#   https://github.com/ParBLiSS/FastANI/issues/28
# Not specifying number of threads defaults to one thread

# Run fastANI
#   Convert all-vs-all long format to matrix format in R (redundant to run again with --matrix)
fastANI --ql $genomes_list --rl $genomes_list -o $outdir/fastani_all_vs_all.txt --threads $threads
