#!/usr/bin/env python3

import sys
import re
from pathlib import Path

# Read the inputs
model_file = Path(sys.argv[1])
busco_file = Path(sys.argv[2])
aln_dir = Path(sys.argv[3])
output_file = Path(sys.argv[4])

# Read BUSCO IDs to retain
#   "keep" is a set (indicated by {...} syntax)
#   sets only store unique values
with open(busco_file) as f:
    keep = {line.strip() for line in f}

# Convert original alignment filenames into BUSCO IDs
def get_busco_id(filename):
    """
    Convert:
        10008at4827.clipkit.aln
        10008at4827.trimmed.aln

    into:
        10008at4827
    """
    return re.sub(r"\.(clipkit|trimmed)\.aln$", "", filename)

# Rename alignment files (just add .aln suffix to the BUSCO ID)
def new_alignment_name(old_name):
    """
    Convert old IQ-TREE partition names to the softlinked names.

    10008at4827.clipkit.aln -> 10008at4827.aln
    """
    return get_busco_id(old_name) + ".aln"


# Make empty lists
charset_lines = []
partition_lines = []

in_partition = False

with open(model_file) as f:
    for line in f:
        stripped = line.strip()

        # charset lines
        if stripped.startswith("charset"):

            # r: raw string (interpret backslashes literally)
            #   Oh... so it interprets the backslashes literally to pass them to regex which does not interpret them literally???
            # \s+: one or more white space
            # \S+: one or more non-white space <-- interesting!
            # The parentheses create a capturing group
            match = re.search(r"charset\s+(\S+)\s*=", line)

            if match:
                old_name = match.group(1)
                busco = get_busco_id(old_name)

                # If that BUSCO is in keep, create new charset line and store in list
                if busco in keep:
                    new_name = new_alignment_name(old_name)

                    charset_lines.append(
                        f"charset {new_name} = {aln_dir}/{new_name}: ;\n"
                    )


        # "Flip switch" from charset mode to partitiion mode 
        #   in_partition starts out as false
        #   once the line "charpartition" is encountered, it becomes true, 
        #   and the next lines are processed as partition lines until the end of the partition block is reached (indicated by a semicolon).
        elif stripped.startswith("charpartition"):
            in_partition = True


        elif in_partition:

            # end partition block
            if stripped == ";":
                break

            # Extract alignment name after the model name.
            # Accept either comma- or semicolon-terminated entries and
            # optional {params} so the last partition line is not dropped.

            # The ? makes the regex \S+ non-greedy (lazy)
            #   Instead of matching as much as possible,
            #   it means, match as little as possible while still allowing the overall regex to match.
            # (?:...) is a non-capturing group (does not create a capturing group)
            # \{ matches a literal {
            # .*? matches any character (.) zero or more times (*) but as few times as possible (?), up to the first occurrence of the next part of the regex
            # )? means the whole (?:...) section is optional
            # \s* matches zero or more whitespace characters
            # ([,;]) is the second capturing group, which captures either a comma or a semicolon
            match = re.search(
                r":\s+(\S+?)(?:\{.*?\})?\s*([,;])\s*$",
                stripped
            )

            if match:
                old_name = match.group(1)
                busco = get_busco_id(old_name)

                if busco in keep:
                    new_name = new_alignment_name(old_name)

                    # Replace alignment name but preserve model + parameters
                    newline = re.sub(
                        re.escape(old_name),
                        new_name,
                        stripped
                    )

                    partition_lines.append(newline)

                # Semicolon marks the final charpartition entry.
                if match.group(2) == ";":
                    break


with open(output_file, "w") as out:

    out.write("#nexus\n")
    out.write("begin sets;\n\n")

    for line in charset_lines:
        out.write("  " + line)

    out.write("\n  charpartition mymodels =\n")

    for i, line in enumerate(partition_lines):
        content = line.rstrip()
        content = re.sub(r"[,;]\s*$", "", content)

        if i < len(partition_lines)-1:
            out.write("    " + content + ",\n")
        else:
            out.write("    " + content + ";\n")

    out.write("\nend;\n")


print(f"Wrote {output_file}")
print(f"Retained {len(partition_lines)} partitions")