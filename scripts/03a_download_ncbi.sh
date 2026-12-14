#!/bin/bash

# Download all Mucorales genomes

# Activate conda environment
conda activate ncbi-datasets_env # version 18.17.1

# Config
project_dir="/scr1/users/dirksa/projects/mucorales"
seqs_dir="$project_dir/seqs"
ncbi_dir="$seqs_dir/ncbi"
mkdir -p $ncbi_dir && cd $ncbi_dir

# Download all genomes
#   302 Mucorales genomes as of December 14, 2026
datasets download genome taxon "Mucorales" --filename mucorales_genomes.zip
outgroup=$(echo "GCA_016758905 GCA_025399195 GCA_054906655")
datasets download genome accession $outgroup --filename outgroup_genomes.zip
for genomes in mucorales_genomes outgroup_genomes
do
    unzip "$genomes".zip && rm "$genomes".zip md5sum.txt README.md
done
mv ncbi_dataset/data/GC* . 
rm -r ncbi_dataset

# Explore datasets data
#   To preserve line breaks in a multi-line variable, wrap in double quotes
downloaded=$(ls | grep -o "GC[AF]_[0-9]*" | sort | uniq)
echo "$downloaded" | wc -l
ncbi=$(datasets summary genome taxon "Mucorales" | grep -o "GC[AF]_[0-9]*" | sort | uniq)
echo "$ncbi" | wc -l 
comm <(echo "$ncbi") <(echo "$downloaded")

# Download missing genomes only
missing=$(comm -23 <(echo "$ncbi") <(echo "$downloaded"))
datasets download genome accession $missing --filename new_genomes.zip
unzip new_genomes.zip && rm new_genomes.zip md5sum.txt README.md
mv ncbi_dataset/data/GC* . 
rm -r ncbi_dataset
