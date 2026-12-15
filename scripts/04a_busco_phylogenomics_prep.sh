#!/bin/bash

# BUSCO phylogenomics: prepare data

#SBATCH --job-name=loci
#SBATCH --cpus-per-task=64
#SBATCH --mem=500G
#SBATCH --time=20-00:00:00
#SBATCH --output=/home/dirksa/logs/%x-%j.out
#SBATCH --error=/home/dirksa/logs/%x-%j.err

set -euo pipefail

# Activate conda environment
eval "$(conda shell.bash hook)"
conda activate busco-phylogenomics_env

# Define variables
threads=$SLURM_CPUS_PER_TASK
project_dir="/scr1/users/dirksa/projects/mucorales"
seqs_dir="$project_dir/seqs"
busco_dir="$seqs_dir/busco"
phylo_dir="$project_dir/phylo"
out_dir="$phylo_dir/run_20260713"
busco_select="$out_dir/buscos"
data_dir="$project_dir/phylo"
list="$data_dir/summary.txt"
mkdir -p "$busco_select" && cd "$out_dir"

# Do all NCBI reference genomes have a corresponding non-reference genome? 

# Version 1
gca=( "$busco_dir"/GCA_* )
gcf=( "$busco_dir"/GCF_* )
gca_ids=()
for dir in "${gca[@]}"; do
    [[ -d "$dir" ]] || continue
    gca_ids+=( "${dir##*/GCA_}" )
done
for dir in "${gcf[@]}"; do
    [[ -d "$dir" ]] || continue
    accession="${dir##*/GCF_}"
    if [[ " ${gca_ids[*]} " =~ " ${accession} " ]]; then
        echo "MATCH: $dir"
    else
        echo "MISSING: $dir"
    fi
done

# Version 2
#   Declare an associate array (a key-value dictionary)
declare -A gca_ids
#   ##: Removes the longest matching prefix. In this case, the entire file path up to /GCA_
for dir in "$busco_dir"/GCA_*; do
    [[ -d "$dir" ]] || continue
    accession="${dir##*/GCA_}"
    gca_ids["$accession"]=1
done
#   ${var:+word} (with colon). Expands to word only if var is set and non-empty; otherwise, it expands to nothing. 
#   ${var+word} (without colon). Expands to word if var is set, even if its value is an empty string ("").
for dir in "$busco_dir"/GCF_*; do
    [[ -d "$dir" ]] || continue
    accession="${dir##*/GCF_}"
    # Evaluate if the resulting string is nonempty
    # "_" could be anything... it just adds a value that evaluates as nonempty = TRUE
    if [[ ${gca_ids[$accession]+_} ]]; then
        echo "MATCH: $dir"
    else
        echo "MISSING: $dir"
    fi
done

# Version 3
declare -A gca_ids
for dir in "$busco_dir"/GCA_*; do
    [[ -d "$dir" ]] || continue
    accession="${dir##*/GCA_}"
    gca_ids["$accession"]=1
done
#   -v is a conditional expression that tests whether a variable or array element is set.
#   The single quotes prevent the shell from expanding $accession before -v evaluates the expression.
for dir in "$busco_dir"/GCF_*; do
    [[ -d "$dir" ]] || continue
    accession="${dir##*/GCF_}"
    if [[ -v 'gca_ids[$accession]' ]]; then
        echo "MATCH: $dir"
    else
        echo "MISSING: $dir"
    fi
done

# Yes... for simplicity, ignore redundant GCF assemblies

# Make sure sample list exists and is formatted correctly
dos2unix "$list"
function file_ends_with_newline() {
    [[ $(tail -c1 "$1" | wc -l) -gt 0 ]]
}
if ! file_ends_with_newline "$list"; then
    echo "" >> "$list"
fi
tac "$list" | sed '/[^[:space:]]/,$!d' | tac > "$out_dir/tmp.txt"
mv "$out_dir/tmp.txt" "$list" 

# Get final subset of BUSCOs to analyze
#   NCBI GCA non-ref genomes, BUSCO single-copy > 80% (241/271, including three outgroup taxa)
ls -d "$busco_dir/GCA"* | while read -r dir
do
    complete=$(grep -o "S:[0-9]*" "$dir/short_summary"*.txt | grep -o "[0-9]*")
    echo "$dir has completeness of $complete percent"
    if [[ $complete -ge 80 ]]
    then
        ln -s "$dir" "$busco_select/$(basename "$dir")"
    fi
done
#   CHOP genomes (37)
while IFS=$'\t' read -r select pass species run reads rest
do
    if [[ $select == "1" ]]
    then
        echo "$run"
        ln -s "$busco_dir/$run" "$busco_select/$run"
    fi
done < "$list"

# Analyzed 278 genomes in July. As of December 14, 2026: 261 high-quality NCBI genomes and 38 high-quality CHOP genomes. 

# Run count script
count_buscos.py -i "$busco_select" > "$out_dir/count.log"

# Determine number of BUSCOs at each cutoff
#   Exclude a row that was unwantedly added
echo -e "cutoff\tcount" > "$out_dir/cutoff.log"
for cutoff in {1..100}
do
    awk -v cutoff="$cutoff" '
        $3 ~ /^[0-9]+(\.[0-9]+)?$/ && $4 != "BUSCO" && $3 > cutoff {
            count++
        }
        END {
            print cutoff "\t" count + 0
        }
    ' "$out_dir/count.log" >> "$out_dir/cutoff.log"
done

# Taxon inclusion threshold values (number of taxa/genomes):
#   33% (2919)
#   50% (2917)
#   75% (2606)
#   90% (2421)
#   95% (1952)
#   98% (1151)
#   99% (357)
#   rare (< 75% of taxa) (remove BUSCOs present in most samples, keep only rarer BUSCOs)

# Align and trim the BUSCOs
#   This python script is important because it ensures that the selected BUSCOs are single-copy.
#   The output dir cannot exist already
#   33% will align and trim all BUSCOs with TrimAl (automated1 strategy, which combines gappy out and strict)
prep_buscos.py  -i "$busco_select" -o "$out_dir/alignments" -psc 33 -t "$threads" --supermatrix_only

# Move files
mv "$out_dir/alignments/supermatrix/sequences" "$out_dir/alignments/seqs"
mv "$out_dir/alignments/supermatrix/alignments" "$out_dir/alignments/aln"
mv "$out_dir/alignments/supermatrix/trimmed_alignments" "$out_dir/alignments/aln_trimal"
rm -r "$out_dir/alignments/supermatrix"

# Trim with ClipKIT
#   The default trimming method is -m gappy (removes gappy sites)
#   Just removes gappy sites? That's not even parsimony focused then... 
conda deactivate
conda activate clipkit_env
aln_dir="$out_dir/alignments/aln"
# gappy out (default)
clipkit_dir="$out_dir/alignments/aln_clipkit"
mkdir -p "$clipkit_dir" && cd "$clipkit_dir"
ls "$aln_dir/"*".aln" | while read -r input
do
    clipkit "$input" -o "$clipkit_dir/$(basename "$input" .aln).clipkit.aln"
done
# kpi-gappy (parsimony informative and gappy out)
clipkit_dir="$out_dir/alignments/aln_clipkit2"
mkdir -p "$clipkit_dir" && cd "$clipkit_dir"
ls "$aln_dir/"*".aln" | while read -r input
do
    clipkit "$input" -m kpi-gappy -o "$clipkit_dir/$(basename "$input" .aln).clipkit.aln"
done
conda deactivate
conda activate busco-phylogenomics_env

# Get loci trees
#   For each trimming method, 2919 gene trees are inferred
for method in trimal clipkit clipkit2;
do
    aln_dir="$out_dir/alignments/aln_$method"
    loci_dir="$out_dir/loci/$method"
    mkdir -p "$loci_dir" && cd "$loci_dir"
    iqtree -S "$aln_dir" -B 1000 -msub nuclear --prefix loci -T "$threads"
done

# Map loci trees to alignment files (processed in alphabetical order)
#   All three should be the same (besides the alignment suffix)
for method in trimal clipkit clipkit2;
do
    loci_dir="$out_dir/loci/$method"
    grep "Reading alignment file" $loci_dir/loci.log | \
    # Remove everything before busco ID with greedy matching
    sed 's/.*\///' | \
    # Remove everything after "..."
    sed 's/ \.\.\..*//' | \
    # Add line numbers to the output (NR = number of records)
    awk '{print NR "\t" $0}' > $loci_dir/tree_alignment_mapping.tsv
done
