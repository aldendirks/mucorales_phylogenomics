#!/bin/bash

# Summarize BUSCO phylogenomics results

# Config
project_dir="/scr1/users/dirksa/projects/mucorales"
phylo_dir="$project_dir/phylo/run_20260713"
cutoff_values=(33 75 90 95 98 99 100)
trim_strategy=("clipkit" "clipkit2" "trimal")

# Create summary
cd $phylo_dir
printf "method\ttrim\tcutoff\ttaxa\tpartitions_all\tsites_all\tpartitions_original\tpartitions_good\tsites_good\tlikelihood_unconstrained\tlikelihood_ml\tlikelihood_consensus\n" > $phylo_dir/summary.tsv
for method in "concat" "coalescent"; do
    for trim in "${trim_strategy[@]}"; do
        input=$(grep "Input data: " "$phylo_dir/loci/$trim/loci.iqtree")
        taxa=$(echo "$input" | awk '{print $3}')
        partitions=$(echo "$input" | awk '{print $6}')
        sites=$(echo "$input" | awk '{print $9}')
        for cutoff in "${cutoff_values[@]}"; do
            input_original=$(cat "$phylo_dir/concat/$trim-$cutoff/busco_ids.txt" | wc -l)
            input_good=$(grep "Input data: " "$phylo_dir/concat/$trim-$cutoff/iqtree/concat.iqtree")
            taxa_good=$(echo "$input_good" | awk '{print $3}')
            partitions_good=$(echo "$input_good" | awk '{print $6}')
            sites_good=$(echo "$input_good" | awk '{print $9}')
            likelihood_unconstrained=$(grep "Unconstrained log-likelihood (without tree):" "$phylo_dir/concat/$trim-$cutoff/iqtree/concat.iqtree" | grep -oE "[+-]?[0-9]+(\.[0-9]+)?")
            likelihood_ml=$(grep "Log-likelihood of the tree:" "$phylo_dir/concat/$trim-$cutoff/iqtree/concat.iqtree" | grep -oE "[+-]?[0-9]+(\.[0-9]+)?" | head -n 1)
            likelihood_consensus=$(grep "Log-likelihood of consensus tree: " "$phylo_dir/concat/$trim-$cutoff/iqtree/concat.iqtree" | grep -oE "[+-]?[0-9]+(\.[0-9]+)?")
            printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$method" "$trim" "$cutoff" "$taxa" "$partitions" "$sites" "$input_original" "$partitions_good" "$sites_good" "$likelihood_unconstrained" "$likelihood_ml" "$likelihood_consensus" >> $phylo_dir/summary.tsv
        done 
    done
done
