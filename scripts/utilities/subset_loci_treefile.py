#!/usr/bin/env python3

import sys
import re

treefile = sys.argv[1]
partition_file = sys.argv[2]
busco_file = sys.argv[3]
output = sys.argv[4]


# BUSCOs to keep
with open(busco_file) as f:
    keep = {x.strip() for x in f}


# Extract partition order
partitions = []

with open(partition_file) as f:
    for line in f:
        if line.strip().startswith("charset"):
            name = re.search(r"charset\s+(\S+)", line).group(1)

            busco = re.sub(
                r"\.(clipkit|trimmed)\.aln$",
                "",
                name
            )

            partitions.append(busco)


# Determine tree numbers to keep
keep_indices = [
    i for i, busco in enumerate(partitions)
    if busco in keep
]


print(f"Keeping {len(keep_indices)} trees")


# Extract trees
with open(treefile) as f:
    trees = [x.strip() for x in f if x.strip()]


if len(trees) != len(partitions):
    raise ValueError(
        f"Number of trees ({len(trees)}) != partitions ({len(partitions)})"
    )


with open(output, "w") as out:
    for i in keep_indices:
        out.write(trees[i] + "\n")