#!/bin/bash

# Activate conda env
conda activate ncbi-datasets_env # version 18.17.1

# Config
project_dir="/scr1/users/dirksa/projects/mucorales"
seqs_dir="$project_dir/seqs"
ncbi_dir="$seqs_dir/ncbi"
phylo_dir="$project_dir/phylo"
accessions="$phylo_dir/accessions.txt"
metadata="$phylo_dir/metadata.jsonl"
tax_ids="$phylo_dir/tax_ids.txt"
taxonomy="$phylo_dir/taxonomy.jsonl"

# Get accessions list
mkdir -p "$phylo_dir" && cd "$phylo_dir"
ls "$ncbi_dir" | grep -E -o 'GC[AF]_[0-9]+\.[0-9]+' > "$accessions"

# Get genome metadata for each accession
datasets summary genome accession --inputfile "$accessions" --as-json-lines > "$metadata"

# Get taxonomy information for each tax_id
jq -r '.organism.tax_id' "$metadata" | sort -u > "$tax_ids"
datasets summary taxonomy taxon --as-json-lines --inputfile "$tax_ids" > "$taxonomy"

# Run python script to output a table with the taxonomy information for each tax_id
get_taxonomy.py
