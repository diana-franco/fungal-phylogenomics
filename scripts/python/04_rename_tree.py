
"""Rename phylogenomic tree tips using a validated taxon mapping."""

from pathlib import Path
import csv
from io import StringIO

from Bio import Phylo


# Project paths
ROOT = Path(__file__).resolve().parents[2]

TREE_FILE = ROOT / "example_data" / "SpeciesTree_rooted_79.txt"
MAPPING_FILE = ROOT / "results" / "mapping_79_taxa.csv"
OUTPUT_TREE = ROOT / "results" / "SpeciesTree_79_renamed.txt"


def tree_signature(clade):
    """Record tree structure, branch lengths and node support."""
    return (
        clade.branch_length,
        clade.confidence,
        tuple(tree_signature(child) for child in clade.clades)
    )


def main():

    # 1. Check input files
    for file in (TREE_FILE, MAPPING_FILE):
        if not file.is_file():
            raise FileNotFoundError(f"Input file not found: {file}")

    # 2. Load and validate taxon mapping
    mapping = {}

    with MAPPING_FILE.open("r", encoding="utf-8") as csvfile:
        reader = csv.DictReader(csvfile)

        for row in reader:
            label = row["tree_label"]
            name = row["display_name"]

            if not label.strip() or not name.strip():
                raise ValueError("Empty taxon label in mapping")

            if label in mapping:
                raise ValueError(f"Duplicate tree label: {label}")

            mapping[label] = name

    # 3. Read the original species tree
    tree = Phylo.read(TREE_FILE, "newick")
    tips = tree.get_terminals()
    original_labels = [tip.name for tip in tips]

    if len(original_labels) != len(set(original_labels)):
        raise ValueError("Duplicate labels in original tree")

    original_signature = tree_signature(tree.root)

    # 4. Check mapping completeness
    missing = set(original_labels) - set(mapping)
    extra = set(mapping) - set(original_labels)

    if missing:
        raise ValueError(f"Missing labels: {sorted(missing)}")

    if extra:
        raise ValueError(f"Unexpected labels: {sorted(extra)}")

    new_labels = [mapping[label] for label in original_labels]

    if len(new_labels) != len(set(new_labels)):
        raise ValueError("Duplicate display names detected")

    # 5. Rename tree tips
    for tip in tips:
        tip.name = mapping[tip.name]

    # 6. Validate tree integrity
    if tree_signature(tree.root) != original_signature:
        raise ValueError("Tree structure or branch lengths changed")

    # 7. Serialize tree without rounding branch lengths
    buffer = StringIO()

    Phylo.write(
        tree,
        buffer,
        "newick",
        format_branch_length="%.17g",
        format_confidence="%.17g"
    )

    # 8. Validate the serialized Newick tree
    buffer.seek(0)
    exported_tree = Phylo.read(buffer, "newick")

    # Account for Biopython's root branch serialization
    if (
        tree.root.branch_length is None
        and exported_tree.root.branch_length == 0.0
    ):
        exported_tree.root.branch_length = None

    if tree_signature(exported_tree.root) != original_signature:
        raise ValueError("Tree integrity changed during Newick export")

    exported_labels = [
        tip.name for tip in exported_tree.get_terminals()
    ]

    if exported_labels != new_labels:
        raise ValueError("Exported taxon labels do not match mapping")

    # 9. Save validated tree
    OUTPUT_TREE.parent.mkdir(parents=True, exist_ok=True)

    OUTPUT_TREE.write_text(
        buffer.getvalue(),
        encoding="utf-8"
    )

    # 10. Report validation results
    print("Mapping validation passed")
    print("Tree topology and branch length checks passed")
    print("Node support checks passed")
    print("Newick export validation passed")
    print(f"Total taxa: {len(tips)}")
    print(f"Mapped taxa: {len(new_labels)}")
    print("Missing labels: 0")
    print("Duplicate labels: 0")
    print(f"Output tree: {OUTPUT_TREE}")


if __name__ == "__main__":
    main()

