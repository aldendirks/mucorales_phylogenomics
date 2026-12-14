#!/bin/bash

# Remove adapter sequences with NCBI's FCS tool suite

# Activate conda environment
conda activate ncbi-fcs_env # version 0.5.5 

# Config
fcs="/home/dirksa/software/fcs-adaptor"
export $(cat $fcs/.env | xargs)
project_dir="/scr1/users/dirksa/projects/mucorales"
seqs_dir="$project_dir/seqs"
flye_dir="$seqs_dir/flye"
fcs_dir="$seqs_dir/fcs"

# $fcs/.env:
#   NCBI_FCS_REPORT_ANALYTICS=0
#   SIFA="/home/dirksa/software/fcs-adaptor/fcs-adaptor.sif"
#   SIFG="/home/dirksa/software/fcs-adaptor/fcs-gx.sif"
#   GXDB_LOC="/scr1/users/dirksa/db/fcs"
#   FCS_DEFAULT_IMAGE="/home/dirksa/software/fcs-adaptor/fcs-gx.sif"

# Run FCS adaptor screening tool
ls -d $flye_dir/* | while read -r dir
do
    sample="$(basename $dir)"
    mkdir -p "$fcs_dir/$sample" && cd "$fcs_dir/$sample"
    fasta="$dir/assembly.fasta"
    run_fcsadaptor.sh --euk --fasta-input "$fasta" \
    --output-dir "$fcs_dir/$sample" --container-engine singularity \
    --image "$SIFA"
done

# Run FCS adaptor removal tool
ls -d $flye_dir/* | while read -r dir
do
    sample="$(basename $dir)"
    cd "$fcs_dir/$sample"
    fasta="$dir/assembly.fasta"
    fcs.py clean genome --input $fasta \
    --action-report "$fcs_dir/$sample/fcs_adaptor_report.txt" \
    --output "$fcs_dir/$sample/clean_noadaptors.fasta" \
    --contam-fasta-out "$fcs_dir/$sample/contam_adaptors.fasta"
done
