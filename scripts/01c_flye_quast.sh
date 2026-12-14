#!/bin/bash

# Evaluate Flye assembly statistics with QUAST

# Activate conda environment
conda activate quast_env # version 5.3.0

# Config
project_dir="/scr1/users/dirksa/projects/mucorales"
seqs_dir="$project_dir/seqs"
flye_dir="$seqs_dir/flye"
data_dir="$project_dir/data"
quast_dir="$data_dir/quast/flye"

# Run QUAST
for dir in $flye_dir/*; do
    sample="$(basename $dir)"
    mkdir -p "$quast_dir/$sample" && cd "$quast_dir/$sample"
    quast "$dir/assembly.fasta" -o "$quast_dir/$sample"
done

# Summarize QUAST results with MultiQC
#   Make sure to treat dir name as the sample name with the --dirs flag!
conda deactivate
conda activate multiqc_env # version 1.33
multiqc "$quast_dir" --dirs -o "$quast_dir/multiqc_report"
mv "$quast_dir/multiqc_report/multiqc_report.html" "$quast_dir/multiqc_report/multiqc_report_quast_flye.html"