#!/bin/bash

# Extract rDNA ITS sequences from genomes

# Activate conda environment
conda activate extractITS_env

# Config
project_dir="/scr1/users/dirksa/projects/mucorales"
seqs_dir="$project_dir/seqs"
flye_dir="$seqs_dir/flye"
rDNA_dir="$seqs_dir/barcodes"

# Run extractITS
for dir in $flye_dir/*
do
    run=$(basename $dir)
    mkdir -p $rDNA_dir/$run
    extractITS.py -i $dir/assembly.fasta -o $rDNA_dir/$run --which all -t 32
done

# Organize files
> $rDNA_dir/ITS_sequences.fasta
for dir in $rDNA_dir/* 
do
    run=$(basename $dir)
    sed 's/>/>'$run'_/g' $dir/assembly.full.fasta >> $rDNA_dir/ITS_sequences.fasta
done
