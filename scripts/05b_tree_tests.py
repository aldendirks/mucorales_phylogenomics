#!/usr/bin/env python3

import argparse
import csv
import glob
import re
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path

class TreeTestError(Exception):
    pass # a Python statement that does nothing

@dataclass
class Node:
    label: str = ""
    children: list["Node"] = field(default_factory=list)
    length: str = ""

class NewickParser:
    def __init__(self, text: str):
        self.text = text
        self.pos = 0

    def parse(self) -> Node:
        node = self._subtree()
        self._space()
        if self.pos < len(self.text) and self.text[self.pos] == ";":
            self.pos += 1
        self._space()
        if self.pos != len(self.text):
            raise TreeTestError(f"Unexpected text in Newick tree near {self.text[self.pos:self.pos + 30]!r}")
        return node

    def _space(self) -> None:
        while self.pos < len(self.text):
            if self.text[self.pos].isspace():
                self.pos += 1
            elif self.text[self.pos] == "[":
                end = self.text.find("]", self.pos + 1)
                if end < 0:
                    raise TreeTestError("Unterminated comment in Newick tree")
                self.pos = end + 1
            else:
                break

    def _label(self) -> str:
        self._space()
        if self.pos >= len(self.text) or self.text[self.pos] in "(),:;":
            return ""
        if self.text[self.pos] == "'":
            self.pos += 1
            chars: list[str] = []
            while self.pos < len(self.text):
                char = self.text[self.pos]
                self.pos += 1
                if char == "'":
                    if self.pos < len(self.text) and self.text[self.pos] == "'":
                        chars.append("'")
                        self.pos += 1
                    else:
                        return "".join(chars)
                else:
                    chars.append(char)
            raise TreeTestError("Unterminated quoted label in Newick tree")

        start = self.pos
        while self.pos < len(self.text) and self.text[self.pos] not in "(),:;[]" and not self.text[self.pos].isspace():
            self.pos += 1
        return self.text[start:self.pos]

    def _subtree(self) -> Node:
        self._space()
        if self.pos >= len(self.text):
            raise TreeTestError("Unexpected end of Newick tree")
        if self.text[self.pos] == "(":
            self.pos += 1
            children = [self._subtree()]
            self._space()
            while self.pos < len(self.text) and self.text[self.pos] == ",":
                self.pos += 1
                children.append(self._subtree())
                self._space()
            if self.pos >= len(self.text) or self.text[self.pos] != ")":
                raise TreeTestError("Expected ')' in Newick tree")
            self.pos += 1
            node = Node(label=self._label(), children=children)
        else:
            label = self._label()
            if not label:
                raise TreeTestError("Expected a taxon label in Newick tree")
            node = Node(label=label)

        self._space()
        if self.pos < len(self.text) and self.text[self.pos] == ":":
            self.pos += 1
            self._space()
            start = self.pos
            while self.pos < len(self.text) and self.text[self.pos] not in ",);[" and not self.text[self.pos].isspace():
                self.pos += 1
            node.length = self.text[start:self.pos]
            if not node.length:
                raise TreeTestError("Missing branch length in Newick tree")
        return node


def read_newick_trees(path: Path) -> list[Node]:
    text = path.read_text(encoding="utf-8")
    trees: list[Node] = []
    start = 0
    quoted = False
    comment_depth = 0
    i = 0
    while i < len(text):
        char = text[i]
        if char == "'" and comment_depth == 0:
            if quoted and i + 1 < len(text) and text[i + 1] == "'":
                i += 2
                continue
            quoted = not quoted
        elif not quoted:
            if char == "[":
                comment_depth += 1
            elif char == "]" and comment_depth:
                comment_depth -= 1
            elif char == ";" and comment_depth == 0:
                segment = text[start:i + 1].strip()
                if segment:
                    trees.append(NewickParser(segment).parse())
                start = i + 1
        i += 1
    if text[start:].strip():
        raise TreeTestError(f"{path}: Newick tree is missing a final semicolon")
    if not trees:
        raise TreeTestError(f"{path}: no Newick trees found")
    return trees


def leaf_labels(node: Node) -> list[str]:
    if not node.children:
        return [node.label]
    return [label for child in node.children for label in leaf_labels(child)]


def prune_tree(node: Node, taxa: set[str]) -> Node | None:
    if not node.children:
        return Node(label=node.label) if node.label in taxa else None
    children = [pruned for child in node.children if (pruned := prune_tree(child, taxa)) is not None]
    if not children:
        return None
    if len(children) == 1:
        return children[0]
    return Node(children=children)


def topology_signature(node: Node) -> tuple:
    if not node.children:
        return ("tip", node.label)
    return ("node", tuple(sorted(topology_signature(child) for child in node.children)))


def quote_label(label: str) -> str:
    if re.fullmatch(r"[^\s(),:;\[\]']+", label):
        return label
    return "'" + label.replace("'", "''") + "'"


def to_newick(node: Node) -> str:
    if not node.children:
        return quote_label(node.label)
    return "(" + ",".join(to_newick(child) for child in node.children) + ")"


def read_fasta(path: Path) -> tuple[list[tuple[str, list[str]]], set[str]]:
    records: list[tuple[str, list[str]]] = []
    label: str | None = None
    sequence: list[str] = []
    for line_number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if line.startswith(">"):
            if label is not None:
                records.append((label, sequence))
            label = line[1:].strip()
            if not label:
                raise TreeTestError(f"{path}:{line_number}: empty FASTA header")
            sequence = []
        elif line.strip():
            if label is None:
                raise TreeTestError(f"{path}:{line_number}: sequence appears before the first FASTA header")
            sequence.append(line.strip())
    if label is not None:
        records.append((label, sequence))
    if not records:
        raise TreeTestError(f"{path}: no FASTA records found")
    labels = [name for name, _ in records]
    if len(labels) != len(set(labels)):
        raise TreeTestError(f"{path}: duplicate FASTA headers")
    return records, set(labels)


def read_mapping(path: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for line_number, row in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if not row or not row[0].strip() or row[0].lstrip().startswith("#"):
                continue
            if len(row) < 2 or not row[1].strip():
                raise TreeTestError(f"{path}:{line_number}: expected tab-separated alignment-header and tree-tip columns")
            key, value = row[0].strip(), row[1].strip()
            if key in mapping and mapping[key] != value:
                raise TreeTestError(f"{path}:{line_number}: conflicting mappings for {key!r}")
            mapping[key] = value
    if not mapping:
        raise TreeTestError(f"{path}: no header mappings found")
    return mapping


def locus_id(path: Path) -> str:
    return re.sub(r"\.(clipkit|trimmed)\.aln$", "", path.name)


def model_map(path: Path) -> dict[str, str]:
    text = path.read_text(encoding="utf-8")
    match = re.search(r"\bcharpartition\b[^=]*=\s*(.*?);", text, flags=re.IGNORECASE | re.DOTALL)
    if not match:
        raise TreeTestError(f"{path}: no IQ-TREE charpartition block found")

    models: dict[str, str] = {}
    # Brace blocks (fitted parameters, branch scaling) contain commas; drop them before splitting.
    block = re.sub(r"\{[^{}]*\}", "", match.group(1))
    for entry in re.finditer(r"([^:,;]+?)\s*:\s*([^,;\s]+)", block):
        model = entry.group(1).strip().strip("'\"")
        partition = entry.group(2).strip().strip("'\"")
        name = Path(partition).name
        name = re.sub(r"\.(clipkit|trimmed)\.aln$", "", name)
        name = re.sub(r"\.aln$", "", name)
        if not model or not name:
            continue
        if name in models and models[name] != model:
            raise TreeTestError(f"{path}: locus {name!r} has more than one model")
        models[name] = model
    if not models:
        raise TreeTestError(f"{path}: no locus models found in charpartition block")
    return models


def write_mapped_fasta(path: Path, output: Path, mapping: dict[str, str]) -> set[str]:
    records, _ = read_fasta(path)
    mapped: list[tuple[str, list[str]]] = []
    labels: set[str] = set()
    for label, sequence in records:
        tree_label = mapping.get(label, label)
        if tree_label in labels:
            raise TreeTestError(f"{path}: multiple sequences map to tree tip {tree_label!r}")
        labels.add(tree_label)
        mapped.append((tree_label, sequence))
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="\n") as handle:
        for label, sequence in mapped:
            handle.write(f">{label}\n")
            for line in sequence:
                handle.write(line + "\n")
    return labels


def prepare(args: argparse.Namespace) -> None:
    alignment_dir = Path(args.alignment_dir)
    mapping_path = Path(args.mapping_file)
    model_path = Path(args.model_file)
    tests_dir = Path(args.tests_dir)
    for path in (alignment_dir, mapping_path, model_path):
        if not path.exists():
            raise TreeTestError(f"Required input does not exist: {path}")

    tree_paths = sorted(Path(path) for path in glob.glob(args.tree_pattern))
    if not tree_paths:
        raise TreeTestError(f"No tree files match {args.tree_pattern!r}")
    source_trees: list[tuple[str, Node]] = []
    for tree_path in tree_paths:
        for index, tree in enumerate(read_newick_trees(tree_path), 1):
            source_id = f"{tree_path.name}:{index}"
            labels = leaf_labels(tree)
            if len(labels) != len(set(labels)):
                raise TreeTestError(f"{source_id}: duplicate tip labels")
            source_trees.append((source_id, tree))

    mapping = read_mapping(mapping_path)
    models = model_map(model_path)
    alignment_paths = sorted(alignment_dir.glob("*.aln"))
    if not alignment_paths:
        raise TreeTestError(f"No .aln files found in {alignment_dir}")

    output_alignment_dir = tests_dir / "alignments" / args.trim
    results_dir = tests_dir / "results" / args.trim
    manifest_path = tests_dir / "manifest.tsv"
    tests_dir.mkdir(parents=True, exist_ok=True)
    used_loci: set[str] = set()
    skipped_loci: list[str] = []
    rows: list[dict[str, str]] = []

    for alignment in alignment_paths:
        locus = locus_id(alignment)
        if locus in used_loci:
            raise TreeTestError(f"Multiple alignment files resolve to locus {locus!r}")
        used_loci.add(locus)
        if locus not in models:
            skipped_loci.append(locus)
            continue

        mapped_alignment = output_alignment_dir / alignment.name
        taxa = write_mapped_fasta(alignment, mapped_alignment, mapping)
        if len(taxa) < 3:
            raise TreeTestError(f"{alignment}: fewer than three distinct taxa after header mapping")

        unique: dict[tuple, tuple[Node, list[str]]] = {}
        for source_id, tree in source_trees:
            tree_taxa = set(leaf_labels(tree))
            missing = taxa - tree_taxa
            if missing:
                examples = ", ".join(sorted(missing)[:5])
                raise TreeTestError(f"{source_id}: tree is missing alignment taxa for {locus}: {examples}")
            pruned = prune_tree(tree, taxa)
            if pruned is None or len(leaf_labels(pruned)) < 3:
                raise TreeTestError(f"{source_id}: fewer than three taxa remain after pruning for {locus}")
            signature = topology_signature(pruned)
            if signature not in unique:
                unique[signature] = (pruned, [])
            unique[signature][1].append(source_id)

        locus_results = results_dir / locus
        locus_results.mkdir(parents=True, exist_ok=True)
        candidate_file = locus_results / "competing_trees.nwk"
        aliases_file = locus_results / "tree_aliases.tsv"
        with candidate_file.open("w", encoding="utf-8", newline="\n") as tree_handle, \
             aliases_file.open("w", encoding="utf-8", newline="\n") as alias_handle:
            alias_handle.write("candidate_index\tsource_tree_ids\n")
            for candidate_index, (tree, source_ids) in enumerate(unique.values(), 1):
                tree_handle.write(to_newick(tree) + ";\n")
                alias_handle.write(f"{candidate_index}\t{','.join(source_ids)}\n")

        rows.append({
            "task_id": str(len(rows) + 1),
            "locus": locus,
            "alignment": str(mapped_alignment.resolve()),
            "model": models[locus],
            "tree_file": str(candidate_file.resolve()),
            "aliases_file": str(aliases_file.resolve()),
            "result_dir": str(locus_results.resolve()),
        })

    if skipped_loci:
        (tests_dir / "skipped_loci_no_model.txt").write_text("\n".join(skipped_loci) + "\n", encoding="utf-8")
        print(f"Skipped {len(skipped_loci)} alignments with no model in {model_path} (see skipped_loci_no_model.txt)")
    if not rows:
        raise TreeTestError(f"No alignment in {alignment_dir} has a model in {model_path}")

    with manifest_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Prepared {len(rows)} loci; submit with: sbatch --array=1-{len(rows)}%10 tree_tests.sh run")
    print(f"Manifest: {manifest_path}")


def read_manifest(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise TreeTestError(f"Manifest not found: {path}; run 'tree_tests.sh prepare' first")
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise TreeTestError(f"Manifest is empty: {path}")
    return rows


def run_locus(args: argparse.Namespace) -> None:
    rows = read_manifest(Path(args.manifest))
    task_id = int(args.task_id)
    if task_id < 1 or task_id > len(rows):
        raise TreeTestError(f"Task ID {task_id} is outside manifest range 1-{len(rows)}")
    row = rows[task_id - 1]
    result_dir = Path(row["result_dir"])
    status_file = result_dir / "status.txt"
    alias_rows = list(csv.DictReader(Path(row["aliases_file"]).open(encoding="utf-8"), delimiter="\t"))
    if len(alias_rows) < 2:
        status_file.write_text("SKIPPED: fewer than two unique topologies remain after pruning\n", encoding="utf-8")
        print(f"{row['locus']}: skipped; fewer than two unique topologies")
        return

    command = [
        args.iqtree,
        "-s", row["alignment"],
        "-m", row["model"],
        "--trees", row["tree_file"],
        "--test", "10000",
        "--test-au",
        "--prefix", str(result_dir / "tree_test"),
        "-T", str(args.threads),
    ]
    status_file.write_text("RUNNING\n", encoding="utf-8")
    print("Running:", " ".join(command), flush=True)
    try:
        subprocess.run(command, check=True)
    except subprocess.CalledProcessError as exc:
        status_file.write_text(f"FAILED: IQ-TREE exited with status {exc.returncode}\n", encoding="utf-8")
        raise
    status_file.write_text("DONE\n", encoding="utf-8")


def parse_au_pvalues(path: Path, expected: int) -> list[float]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    au_column: int | None = None
    tree_column: int | None = None
    values: dict[int, float] = {}
    for line in lines:
        fields = line.split()
        normalized = [field.strip().lower() for field in fields]
        if "p-au" in normalized and "tree" in normalized:
            au_column = normalized.index("p-au")
            tree_column = normalized.index("tree")
            continue
        if au_column is None or tree_column is None or len(fields) <= max(au_column, tree_column):
            continue
        try:
            tree_index = int(fields[tree_column])
            pvalue = float(fields[au_column])
        except ValueError:
            continue
        if 0.0 <= pvalue <= 1.0:
            values[tree_index] = pvalue
    if len(values) != expected or set(values) != set(range(1, expected + 1)):
        raise TreeTestError(
            f"{path}: expected p-AU values for trees 1-{expected}, found indices {sorted(values)}"
        )
    return [values[index] for index in range(1, expected + 1)]


def benjamini_hochberg(pvalues: list[float]) -> list[float]:
    if not pvalues:
        return []
    # Sort p-value indices according to the p-value at each index
    order = sorted(range(len(pvalues)), key=pvalues.__getitem__)
    # Initialize adjusted list with same length as pvalues
    adjusted = [1.0] * len(pvalues)
    running = 1.0
    count = len(pvalues)
    # range function: range(start, stop, step)
    #   start at the last p-value, stop before reaching -1 (so to 0), count backwards by 1
    for rank_index in range(count - 1, -1, -1):
        index = order[rank_index]
        rank = rank_index + 1
        running = min(running, pvalues[index] * count / rank)
        adjusted[index] = min(1.0, running)
    return adjusted


def summarize(args: argparse.Namespace) -> None:
    manifest_path = Path(args.manifest)
    rows = read_manifest(manifest_path)
    alpha = float(args.alpha)
    if not 0 < alpha < 1:
        raise TreeTestError("Alpha must be strictly between 0 and 1")

    results: list[dict[str, object]] = []
    all_source_ids: set[str] = set()
    for row in rows:
        result_dir = Path(row["result_dir"])
        status_path = result_dir / "status.txt"
        if not status_path.is_file():
            raise TreeTestError(f"{row['locus']}: missing run status; complete the array job first")
        status = status_path.read_text(encoding="utf-8").strip()
        if status.startswith("SKIPPED:"):
            continue
        if status != "DONE":
            raise TreeTestError(f"{row['locus']}: run did not complete successfully ({status})")

        aliases = list(csv.DictReader(Path(row["aliases_file"]).open(encoding="utf-8"), delimiter="\t"))
        for alias in aliases:
            all_source_ids.update(alias["source_tree_ids"].split(","))
        pvalues = parse_au_pvalues(result_dir / "tree_test.iqtree", len(aliases))
        for candidate_index, (alias, pvalue) in enumerate(zip(aliases, pvalues), 1):
            if int(alias["candidate_index"]) != candidate_index:
                raise TreeTestError(f"{row['locus']}: candidate index mismatch in {row['aliases_file']}")
            results.append({
                "locus": row["locus"],
                "candidate_index": candidate_index,
                "source_tree_ids": alias["source_tree_ids"],
                "p_au": pvalue,
            })

    if not results:
        raise TreeTestError("No completed AU tests were found to summarize")
    adjusted = benjamini_hochberg([float(result["p_au"]) for result in results])
    for result, qvalue in zip(results, adjusted):
        result["q_bh"] = qvalue
        result["rejected"] = qvalue < alpha

    output_dir = manifest_path.parent
    results_path = output_dir / "tree_test_pvalues.tsv"
    with results_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["locus", "candidate_index", "source_tree_ids", "p_AU", "q_BH", "rejected_at_alpha"])
        for result in results:
            writer.writerow([
                result["locus"], result["candidate_index"], result["source_tree_ids"],
                f"{float(result['p_au']):.10g}", f"{float(result['q_bh']):.10g}",
                "yes" if result["rejected"] else "no",
            ])

    counts = {source_id: {"tested_loci": 0, "rejected_loci": 0} for source_id in all_source_ids}
    for result in results:
        for source_id in str(result["source_tree_ids"]).split(","):
            counts[source_id]["tested_loci"] += 1
            if result["rejected"]:
                counts[source_id]["rejected_loci"] += 1
    summary_path = output_dir / "tree_rejection_summary.tsv"
    ordered = sorted(counts.items(), key=lambda item: (item[1]["rejected_loci"], item[0]))
    with summary_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["rank", "source_tree_id", "tested_loci", "rejected_loci"])
        for rank, (source_id, values) in enumerate(ordered, 1):
            writer.writerow([rank, source_id, values["tested_loci"], values["rejected_loci"]])

    print(f"Applied Benjamini-Hochberg correction across {len(results)} locus-topology tests (alpha={alpha:g}).")
    print(f"Per-test p/q values: {results_path}")
    print(f"Trees ranked by fewest rejected loci: {summary_path}")


def make_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Run locus-wise IQ-TREE AU topology tests.")
    subparsers = parser.add_subparsers(dest="command", required=True)

    prepare_parser = subparsers.add_parser("prepare")
    prepare_parser.add_argument("--alignment-dir", required=True)
    prepare_parser.add_argument("--mapping-file", required=True)
    prepare_parser.add_argument("--model-file", required=True)
    prepare_parser.add_argument("--tree-pattern", required=True)
    prepare_parser.add_argument("--tests-dir", required=True)
    prepare_parser.add_argument("--trim", required=True)
    prepare_parser.set_defaults(func=prepare)

    run_parser = subparsers.add_parser("run")
    run_parser.add_argument("--manifest", required=True)
    run_parser.add_argument("--task-id", required=True, type=int)
    run_parser.add_argument("--threads", required=True, type=int)
    run_parser.add_argument("--iqtree", required=True)
    run_parser.set_defaults(func=run_locus)

    summary_parser = subparsers.add_parser("summarize")
    summary_parser.add_argument("--manifest", required=True)
    summary_parser.add_argument("--alpha", type=float, default=0.05)
    summary_parser.set_defaults(func=summarize)
    return parser


def main() -> int:
    args = make_parser().parse_args()
    try:
        args.func(args)
    except (OSError, TreeTestError, subprocess.CalledProcessError, csv.Error) as exc:
        print(f"tree_tests: error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
