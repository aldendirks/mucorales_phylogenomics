#!/bin/bash

# Remove contaminant sequences with NCBI's FCS tool suite

# Get lots of memory
srun --cpus-per-task=32 --mem=512G --pty bash

# Activate conda environment
conda activate ncbi-fcs_env # version 0.5.5 

# Config
fcs="/home/dirksa/software/fcs-adaptor"
export $(cat $fcs/.env | xargs)
project_dir="/scr1/users/dirksa/projects/mucorales"
seqs_dir="$project_dir/seqs"
fcs_dir="$seqs_dir/fcs"
tax="$fcs_dir/taxid.txt"

# $fcs/.env:
#   NCBI_FCS_REPORT_ANALYTICS=0
#   SIFA="/home/dirksa/software/fcs-adaptor/fcs-adaptor.sif"
#   SIFG="/home/dirksa/software/fcs-adaptor/fcs-gx.sif"
#   GXDB_LOC="/scr1/users/dirksa/db/fcs"
#   FCS_DEFAULT_IMAGE="/home/dirksa/software/fcs-adaptor/fcs-gx.sif"

# Format file
dos2unix "$tax"
if [[ -s "$tax" && $(tail -c 1 "$tax" | od -An -t x1) != *0a* ]]; then
    printf '\n' >> "$tax"
fi

# Run FCS-GX
while IFS=$'\t' read -r sample species taxid; do
    out_dir="$fcs_dir/$sample"
    fasta="$out_dir/clean_noadaptors.fasta"
    fcs.py screen genome --fasta "$fasta" --out-dir "$out_dir" --gx-db "$GXDB_LOC" --tax-id "$taxid"
    fcs.py clean genome --input "$fasta" --action-report "$out_dir/clean_noadaptors."$taxid".fcs_gx_report.txt" ]
        --output "$out_dir/clean_gx.fasta" --contam-fasta-out "$out_dir/contam_gx.fasta"
done < "$tax"

# Explore contamination across all samples
cd "$fcs_dir"
head */*.fcs_gx_report.txt | grep -v "#"
