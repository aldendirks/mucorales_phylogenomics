#!/bin/bash

# Run BUSCO on genomes to determine completeness and identify single-copy orthologs for phylogenomics

#SBATCH --job-name=busco
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=4:00:00
#SBATCH --array=1-3%3
#SBATCH --output=/home/dirksa/logs/%x_%A_%a.out
#SBATCH --error=/home/dirksa/logs/%x_%A_%a.err

set -euo pipefail
shopt -s nullglob

# Activate conda environment
eval "$(conda shell.bash hook)"
conda activate busco_env # version 6.1.0

# Config
threads="$SLURM_CPUS_PER_TASK"
task_index=$((SLURM_ARRAY_TASK_ID - 1))
busco_downloads_path="$CONDA_PREFIX/busco_downloads"
project_dir="/scr1/users/dirksa/projects/mucorales"
seqs_dir="$project_dir/seqs"
flye_dir="$seqs_dir/flye"
ncbi_dir="$seqs_dir/ncbi"
busco_dir="$seqs_dir/busco"

# Get Mucorales lineage BUSCO db
# cd $CONDA_PREFIX
# busco --list-datasets
# busco --download mucorales_odb12
# cat $CONDA_PREFIX/busco_downloads/lineages/mucorales_odb12/dataset.cfg
    # name=mucorales_odb12
    # domain=eukaryota
    # creation_date=2025-07-01
    # number_of_BUSCOs=2919
    # number_of_species=42
    # ncbi_taxid=4827
    # max_intron=60000
    # max_seq_len=70000
    # species=aspergillus_nidulans
    # OrthoDB_version=12.0
    # dataset_version=01
# busco --download mucorales_odb12.2
# cat $CONDA_PREFIX/busco_downloads/lineages/mucorales_odb12.2/dataset.cfg
    # name=mucorales_odb12.2
    # domain=eukaryota
    # creation_date=2026-05-13
    # number_of_BUSCOs=2586
    # number_of_species=41
    # ncbi_taxid=4827
    # max_intron=60000
    # max_seq_len=70000
    # species=aspergillus_nidulans
    # OrthoDB_version=12.2
    # dataset_version=01

# Gene annotation information and links are listed in links_to_ODB12.2.txt

# Build sample array and select genome
#   A command substitution $(...) inside an array (...)
dirs=("$flye_dir"/*/ "$ncbi_dir"/*/)
dir="${dirs[$task_index]}"
if [[ -z "$dir" || ! -d "$dir" ]]; then
    echo "ERROR: Invalid directory for task index $task_index"
    exit 1
fi
run=$(basename "$dir")
if [[ -f "${dir}assembly_filtered_sorted.fasta" ]]; then
    genome="${dir}assembly_filtered_sorted.fasta"
else
    genomes=("$dir"*_genomic.fna)
    if (( ${#genomes[@]} == 1 )); then
        genome="${genomes[0]}"
    elif (( ${#genomes[@]} > 1 )); then
        echo "ERROR: Multiple genomic FASTA files found in $dir"
        exit 1
    else
        echo "ERROR: No genome found in $dir"
        exit 1
    fi
fi
echo "Running BUSCO on $genome located at $dir"

# Run BUSCO
mkdir -p "$busco_dir" && cd "$busco_dir"
busco -i "$genome" -l mucorales_odb12 \
-m genome -c $threads -o "$run" \
--offline --download_path $busco_downloads_path -f

# Summarize BUSCO results with MultiQC
#   Create a list of logs to speed up processing
# conda deactivate
# conda activate multiqc_env
# ls $busco_dir/*/short_summary*.txt > $busco_dir/multiqc_file_list.txt
# multiqc -l $busco_dir/multiqc_file_list.txt -o $busco_dir/multiqc_report
# mv $busco_dir/multiqc_report/multiqc_report.html $busco_dir/multiqc_report/busco_multiqc_report.html
