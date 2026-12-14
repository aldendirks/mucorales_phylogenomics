#!/bin/bash

# Evaluate Nanopore read quality with NanoPlot

# Activate conda environment
conda activate nanoplot_env # version 1.46.2

# Config
project_dir="/scr1/users/dirksa/projects/mucorales"
seqs_dir="$project_dir/seqs"
fastq_dir="$seqs_dir/raw"
data_dir="$project_dir/data"
nanoplot_dir="$data_dir/nanoplot"

# Run NanoPlot
for fastq in $seqs_dir/*.fastq.gz
do
    sample=$(basename ${fastq%.fastq.gz})
    mkdir -p $nanoplot_dir/$sample 
    NanoPlot --verbose -o $nanoplot_dir/$sample --fastq $fastq 
done

# Summarize with MultiQC
conda deactivate
conda activate multiqc_env # version 1.33
multiqc $nanoplot_dir --dirs -o $nanoplot_dir/multiqc_report
mv $nanoplot_dir/multiqc_report/multiqc_report.html $nanoplot_dir/multiqc_report/multiqc_report_nanoplot.html
