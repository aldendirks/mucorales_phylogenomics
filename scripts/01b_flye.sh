#!/bin/bash

# Assemble Nanopore reads with Flye

#SBATCH --job-name=flye
#SBATCH --cpus-per-task=48
#SBATCH --mem=50G
#SBATCH --time=2-00:00:00
#SBATCH --array=1-94
#SBATCH --output=/home/dirksa/logs/%x_%A_%a.out
#SBATCH --error=/home/dirksa/logs/%x_%A_%a.err

set -euo pipefail

# Activate conda environment
eval "$(conda shell.bash hook)"
conda activate flye_env # version 2.9.6-b1802

# Config
threads="$SLURM_CPUS_PER_TASK"
task_index=$((SLURM_ARRAY_TASK_ID - 1))
project_dir="/scr1/users/dirksa/projects/mucorales"
seqs_dir="$project_dir/seqs"
fastq_dir="$seqs_dir/raw"
flye_dir="$seqs_dir/flye"

# Define sample
mapfile -t fastq_files < <(ls "$fastq_dir"/*.fastq.gz) # put FASTQ files into array
fastq="${fastq_files[$task_index]}" # take the FASTQ file corresponding to the task index
sample="$(basename "$fastq" .fastq.gz)"

# Run Flye
mkdir -p "$flye_dir/$sample" && cd "$flye_dir/$sample"
flye --nano-hq "$fastq" -o "$flye_dir/$sample" -t "$threads"
