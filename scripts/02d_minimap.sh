#!/bin/bash

# Map contigs to themselves and remove redundant contigs and mitogenome

######## self.paf interpretation ########

# Column 1: query sequence name
# Column 2: query sequence length
# Column 3: query alignment start (0-based)
# Column 4: query alignment end (0-based)
# Column 5: strand relative to target
# Column 6: target sequence name
# Column 7: target sequence length
# Column 8: target alignment start (0-based)
# Column 9: target alignment end (0-based)
# Column 10: number of matching bases
# Column 11: alignment block length
# Column 12: mapping quality (0-255)
# After column 12: optional tags

#########################################

# Activate conda environment
#   minimap2 version 2.30-r1287
#   seqkit version 2.13.0
conda activate seqkit_env

# Config
project_dir="/scr1/users/dirksa/projects/mucorales"
seqs_dir="$project_dir/seqs"
flye_dir="$seqs_dir/flye"
fcs_dir="$seqs_dir/fcs"
minimap_dir="$seqs_dir/minimap"
mito_dir="$seqs_dir/mitogenome"

# Map contigs to themselves
for dir in $flye_dir/*
do
    if [[ -d $dir ]]; then
        echo "Processing $dir"
    else
        echo "Skipping $dir, not a directory"
        continue
    fi 
    sample=$(basename $dir)
    out_dir="$minimap_dir/$sample"
    mkdir -p "$out_dir" && cd "$out_dir"

    # Run minimap2
    ref="$fcs_dir/$sample/clean_gx.fasta"
    asm="$fcs_dir/$sample/clean_gx.fasta"
    minimap2 -ax asm5 "$ref" "$asm" > self.sam
    minimap2 -x asm5 "$ref" "$asm" > self.paf

    # Contigs that matched other contigs with 95% coverage and 100% identity
    awk '$1 != $6 && $2 < $7 && ($4-$3)/$2 > 0.95 && $10/$11 == 1' "$out_dir/self.paf" |\
        cut -f 1 | sort | uniq > "$out_dir/contigs_to_remove.txt"

    # Add mitochondrial contig(s) to list to remove 
    mitogenome="$mito_dir/$sample/fungus_mt.complete.graph1.1.path_sequence.fasta"
    if [[ -f "$mitogenome" ]]; then
        grep ">" "$mitogenome" | grep -o "edge_"[0-9]* |\ 
            sed 's/edge_/contig_/g' >> "$out_dir/contigs_to_remove.txt"
    fi

    # Remove mitogenome and redundant contigs and sort and rename the remaining sequences
    cat "$out_dir/contigs_to_remove.txt"
    seqkit grep -v -f "$out_dir/contigs_to_remove.txt" "$asm" |\
        seqkit sort -l -r | seqkit replace -p '.+' -r 'contig_{nr}' > "$dir/assembly_filtered_sorted.fasta"
done