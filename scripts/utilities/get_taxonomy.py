#!/usr/bin/env python3
import json
import csv

# Input files
accession_file = "accessions.txt"
metadata_file = "metadata.jsonl"
taxonomy_file = "taxonomy.jsonl"

# Output file
output_file = "merged_output.tsv"

# Load accession list
with open(accession_file) as f:
    accessions = set(line.strip() for line in f if line.strip())

# Load metadata JSON
with open(metadata_file) as f:
    metadata_list = [json.loads(line) for line in f if line.strip()]

# Load taxonomy JSON
with open(taxonomy_file) as f:
    taxonomy_data = [json.loads(line) for line in f if line.strip()]

# Build metadata lookup: accession → tax_id, type_status
accession_lookup = {}
for genome in metadata_list:
    acc = genome.get("accession")
    if acc in accessions:
        type_material = genome.get("type_material", {})
        type_status = (
            type_material.get("type_display_text")
            or type_material.get("type_label")
            or genome.get("assembly_info", {}).get("type_material", {}).get("type_display_text")
            or genome.get("assembly_info", {}).get("type_material", {}).get("type_label", "")
        )
        tax_id = genome.get("organism", {}).get("tax_id")
        if tax_id is not None:
            accession_lookup[acc] = {
                "type_status": type_status,
                "tax_id": str(tax_id)
            }

# Build taxonomy lookup: tax_id → family, genus, species
taxonomy_lookup = {}
for tax in taxonomy_data:
    query_ids = tax.get("query", [])
    tax_id = ""
    if query_ids:
        tax_id = str(query_ids[0])
    else:
        taxonomy_tax_id = tax.get("taxonomy", {}).get("tax_id")
        if taxonomy_tax_id is not None:
            tax_id = str(taxonomy_tax_id)

    if not tax_id:
        continue

    classification = tax.get("taxonomy", {}).get("classification", {})
    taxonomy_lookup[tax_id] = {
        "kingdom": classification.get("kingdom", {}).get("name", ""),
        "phylum": classification.get("phylum", {}).get("name", ""),
        "class": classification.get("class", {}).get("name", ""),
        "order": classification.get("order", {}).get("name", ""),
        "family": classification.get("family", {}).get("name", ""),
        "genus": classification.get("genus", {}).get("name", ""),
        "species": classification.get("species", {}).get("name", "")
    }

# Write TSV
with open(output_file, "w", newline="") as out:
    writer = csv.writer(out, delimiter="\t")
    writer.writerow(["accession", "type_status", "type_material", "tax_id", "kingdom", "phylum", "class", "order", "family", "genus", "species"])

    for acc in accessions:
        meta = accession_lookup.get(acc, {})
        tax_id = meta.get("tax_id", "")
        type_status = meta.get("type_status", "")
        type_material = "TRUE" if type_status else "FALSE"
        tax_info = taxonomy_lookup.get(tax_id, {"kingdom":"", "phylum":"", "class":"", "order":"", "family":"", "genus":"", "species":""})
        writer.writerow([
            acc,
            type_status,
            type_material,
            tax_id,
            tax_info["kingdom"],
            tax_info["phylum"],
            tax_info["class"],
            tax_info["order"],
            tax_info["family"],
            tax_info["genus"],
            tax_info["species"]
        ])