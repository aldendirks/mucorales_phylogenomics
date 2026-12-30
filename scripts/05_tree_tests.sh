#!/bin/bash

# Conduct tree tests on a set of candidate species tree topologies for each locus.  
# A tree test provides p-values for whether a candidate topology is significantly worse than alternative topologies.
# So a p-value < 0.05 allows you to *reject* a tree but multiple trees > 0.05 does not prove that any one tree is correct or the best.

# Script runs in three steps: 
#   Prepare inputs: bash 05_tree_tests.sh prepare TRIM
#   Run one locus per SLURM array task: sbatch --array=1-N%10 05_tree_tests.sh run TRIM
#   Summarize results: bash 05_tree_tests.sh summarize TRIM

# Run from scripts/utilities, replace TRIM with clipkit, clipkit2, or trimal,
# and replace N with the task count printed by "prepare".

#SBATCH --job-name=tree-test
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=/home/dirksa/logs/%x-%A_%a.log
#SBATCH --error=/home/dirksa/logs/%x-%A_%a-E.log

set -euo pipefail

usage() {
    cat <<'EOF'
Run from scripts/utilities:
  bash 05_tree_tests.sh prepare TRIM
  sbatch --array=1-N%10 05_tree_tests.sh run TRIM
  bash 05_tree_tests.sh summarize TRIM

TRIM is clipkit, clipkit2, or trimal. Replace N with the prepared task count.
EOF
}

mode="${1:-run}"
case "$mode" in
    -h|--help|help) usage; exit 0 ;;
    prepare|run|summarize) ;;
    *) usage >&2; exit 2 ;;
esac

trim="${2:-}"
case "$trim" in
    clipkit|clipkit2|trimal) ;;
    *) echo "Specify a trimming method: clipkit, clipkit2, or trimal." >&2; usage >&2; exit 2 ;;
esac

# Activate conda environment
eval "$(conda shell.bash hook)"
conda activate iqtree3_env # version 3.0.1

# Config
project_dir="/scr1/users/dirksa/projects/mucorales"
data_dir="$project_dir/data"
phylo_dir="$project_dir/phylo"

tree_tests_dir="$phylo_dir/tree_tests/$trim"
mkdir -p "$tree_tests_dir"
manifest="$tree_tests_dir/manifest.tsv"

aln_dir="$phylo_dir/alignments/aln_$trim"
mapping_file="$phylo_dir/tree_tests/aln_to_tree_map.txt"
model_file="$phylo_dir/concat/$trim-33/concat.best_model.nex"

tree_pattern="$data_dir/tree_tests/T*.nwk"

case "$mode" in
    prepare)
        python3 tree_tests.py prepare \
            --alignment-dir "$aln_dir" \
            --mapping-file "$mapping_file" \
            --model-file "$model_file" \
            --tree-pattern "$tree_pattern" \
            --tests-dir "$tree_tests_dir" \
            --trim "$trim"
        ;;
    run)
        : "${SLURM_ARRAY_TASK_ID:?Run this mode as a SLURM array task (set SLURM_ARRAY_TASK_ID).}"
        python3 tree_tests.py run \
            --manifest "$manifest" \
            --task-id "$SLURM_ARRAY_TASK_ID" \
            --threads "${SLURM_CPUS_PER_TASK:-1}" \
            --iqtree "iqtree3"
        ;;
    summarize)
        python3 tree_tests.py summarize \
            --manifest "$manifest" \
            --alpha "${ALPHA:-0.05}"
        ;;
esac
