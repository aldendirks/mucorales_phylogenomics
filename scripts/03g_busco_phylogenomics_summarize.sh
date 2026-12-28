#!/bin/bash

# Summarize BUSCO phylogenomics results

# Config
project_dir="/scr1/users/dirksa/projects/mucorales"
phylo_dir="$project_dir/phylo"
cutoff_values=(33 75 90 95 98 99 100)
trim_strategy=("clipkit" "clipkit2" "trimal")

# Create summary
cd "$phylo_dir"
printf "method\ttrim\tcutoff\ttaxa\tpartitions_all\tsites_all\tpartitions_original\tpartitions_good\tsites_good\n" > "$phylo_dir/phylo_summary.tsv"
for method in "concat"; do
    for trim in "${trim_strategy[@]}"; do
        input=$(grep "Input data: " "$phylo_dir/loci/$trim/loci.iqtree")
        taxa=$(echo "$input" | awk '{print $3}')
        partitions=$(echo "$input" | awk '{print $6}')
        sites=$(echo "$input" | awk '{print $9}')
        for cutoff in "${cutoff_values[@]}"; do
            input_original=$(cat "$phylo_dir/concat/$trim-$cutoff/busco_ids.txt" | wc -l)
            input_good=$(grep "Input data: " "$phylo_dir/concat/$trim-$cutoff/concat.iqtree")
            taxa_good=$(echo "$input_good" | awk '{print $3}')
            partitions_good=$(echo "$input_good" | awk '{print $6}')
            sites_good=$(echo "$input_good" | awk '{print $9}')
            printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$method" "$trim" "$cutoff" "$taxa" "$partitions" "$sites" "$input_original" "$partitions_good" "$sites_good" >> "$phylo_dir/phylo_summary.tsv"
        done 
    done
done
