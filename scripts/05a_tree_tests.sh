#!/bin/bash

# Conduct tree tests on a set of candidate species tree topologies for each locus.  
# A tree test provides p-values for whether a candidate topologies is significantly worse than alternative topologies.
# So a p-value < 0.05 allows you to *reject* a tree but multiple trees > 0.05 does not prove that any one tree is correct or the best.

# Script runs in three steps: 
#   Prepare inputs: tree_tests.sh prepare
#   Run one locus per SLURM array task: sbatch --array=1-N tree_tests.sh run
#   Summarize results: tree_tests.sh summarize

# Replace N with the task count printed by "prepare".

#SBATCH --job-name=tree-test
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=/home/dirksa/logs/%x-%A_%a.log
#SBATCH --error=/home/dirksa/logs/%x-%A_%a-E.log

set -euo pipefail

# Activate conda environment
eval "$(conda shell.bash hook)"
conda activate iqtree3_env # version 3.0.1

# Config
project_dir="/scr1/users/dirksa/projects/mucorales"
phylo_dir="$project_dir/phylo/busco-phylogenomics/20260713-GCA"
trim="clipkit"
cutoff="33"
alignment_dir="$phylo_dir/alignments/aln_$trim"
mapping_file="$phylo_dir/tree_tests/aln_to_tree_map.txt"
model_file="$phylo_dir/concat/$trim-$cutoff/iqtree/concat.best_model.nex"
tree_pattern="$(echo $project_dir/daft/data/rooted_species_tree*75.nwk)"
tests_dir="$phylo_dir/tree_tests"
manifest="$tests_dir/manifest.tsv"

usage() {
    cat <<'EOF'
Usage:
  tree_tests.sh prepare
  sbatch --array=1-N tree_tests.sh run
  tree_tests.sh summarize
EOF
}

# Set the variable mode to the first command-line argument ($1), or use "run" if no argument was provided or the argument is empty.
#   :- in parameter expansion means "use the default value if the variable is unset or empty"
mode="${1:-run}"
case "$mode" in
    prepare)
        python3 tree_tests.py prepare \
            --alignment-dir "$alignment_dir" \
            --mapping-file "$mapping_file" \
            --model-file "$model_file" \
            --tree-pattern "$tree_pattern" \
            --tests-dir "$tests_dir" \
            --trim "$trim"
        ;;
    run)
        # : is a built-in command that does nothing and returns a successful exit status (0)
        # ${VARIABLE:?error message} is bash parameter expansion with an error condition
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
    -h|--help|help)
        usage
        ;;
    *)
        usage >&2
        exit 2
        ;;
esac
