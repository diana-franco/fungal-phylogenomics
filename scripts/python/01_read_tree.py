
"""
Read and inspect a phylogenomic species tree in Newick format.

This script checks the input tree, counts terminal taxa
and displays the first five taxon labels.

Author: Diana Franco
"""

from pathlib import Path
from Bio import Phylo


# Project directories
PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "example_data"

# Input species tree
TREE_FILE = DATA_DIR / "SpeciesTree_rooted.txt"


def main():

    # Check that the input file exists
    if not TREE_FILE.is_file():
        raise FileNotFoundError(
            f"Tree file not found: {TREE_FILE}"
        )

    # Read the phylogenomic tree
    tree = Phylo.read(TREE_FILE, "newick")

    # Extract terminal taxa
    tips = tree.get_terminals()

    # Display basic tree information
    print("Number of taxa:", len(tips))
    print("\nFirst five labels:")

    for tip in tips[:5]:
        print("-", tip.name)


if __name__ == "__main__":
    main()

