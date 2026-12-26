
"""Build a taxonomic mapping from two corresponding Newick trees."""

from pathlib import Path
import csv
import math

from Bio import Phylo

# Project directories
BASE_DIR = Path(__file__).resolve().parents[2]
DATA_DIR = BASE_DIR / "example_data"
RESULTS_DIR = BASE_DIR / "results"

# Input and output files
ACCESSION_TREE = DATA_DIR / "SpeciesTree_rooted.txt"
NAMED_TREE = DATA_DIR / "SpeciesTree_taxa_unique_clean.txt"
OUTPUT_FILE = RESULTS_DIR / "mapping_62_taxa.csv"


def compare_clades(clade_a, clade_b):
    """Check ordered tree structure and branch lengths."""

    if len(clade_a.clades) != len(clade_b.clades):
        return False

    a = clade_a.branch_length
    b = clade_b.branch_length

    if a is None or b is None:
        if a != b:
            return False
    elif not math.isclose(a, b, rel_tol=1e-6, abs_tol=1e-8):
        return False

    return all(
        compare_clades(child_a, child_b)
        for child_a, child_b in zip(clade_a.clades, clade_b.clades)
    )


def main():

    # Validate input files
    for file in (ACCESSION_TREE, NAMED_TREE):
        if not file.exists():
            raise FileNotFoundError(f"Input file not found: {file}")

    # Read phylogenetic trees
    accession_tree = Phylo.read(ACCESSION_TREE, "newick")
    named_tree = Phylo.read(NAMED_TREE, "newick")

    tips_accession = accession_tree.get_terminals()
    tips_species = named_tree.get_terminals()

    # Validate taxon counts
    if len(tips_accession) != len(tips_species):
        raise ValueError("Trees have different numbers of taxa")

    # Validate tree structure
    if not compare_clades(accession_tree.root, named_tree.root):
        raise ValueError(
            "Tree structures or branch lengths differ. "
            "Positional mapping cannot be safely assumed."
        )

    # Validate terminal labels
    for tips in (tips_accession, tips_species):
        labels = [tip.name for tip in tips]

        if any(not label for label in labels):
            raise ValueError("Missing terminal labels")

        if len(labels) != len(set(labels)):
            raise ValueError("Duplicate terminal labels detected")

    # Build taxonomic mapping
    rows = []

    for accession, species in zip(tips_accession, tips_species):
        rows.append({
            "tree_label": accession.name,
            "display_name": species.name
        })

    # Export mapping
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    with OUTPUT_FILE.open("w", newline="", encoding="utf-8") as csvfile:

        writer = csv.DictWriter(
            csvfile,
            fieldnames=["tree_label", "display_name"]
        )

        writer.writeheader()
        writer.writerows(rows)

    print("Tree structure and branch length checks passed")
    print(f"Number of taxa exported: {len(rows)}")
    print(f"Output file: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()

