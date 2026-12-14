#!/bin/bash

# Identify mitogenome in Fly eassembly

# Activate conda environment 
conda activate getorganelle_env # version 1.7.7.1

# Config
project_dir="/scr1/users/dirksa/projects/mucorales"
seqs_dir="$project_dir/seqs"
flye_dir="$seqs_dir/flye"
mito_dir="$seqs_dir/mitogenome"
mkdir -p $mito_dir && cd $mito_dir

# Get fungus db
#get_organelle_config.py --add fungus_mt

# Identify mitogenomes in assemblies
for dir in $flye_dir/*
do
    run=$(basename $dir)
    get_organelle_from_assembly.py -g $dir/assembly_graph.gfa -F fungus_mt -o $mito_dir/$run -t 32
done

# Summarize results
for dir in $mito_dir/*
do
    run=$(basename $dir)
    echo $run
    fasta="$dir/fungus_mt.complete.graph1.1.path_sequence.fasta"
    if [[ -f $fasta ]]; then
        grep ">" $fasta | grep -o "edge_"[0-9]* | sed 's/edge_/contig_/g'
    else
        echo "No mitogenome found for $run"
    fi
    echo
done