
"""Extract terminal taxon labels from a Newick phylogenetic tree."""

from pathlib import Path
from Bio import Phylo

# Project directories
BASE_DIR = Path(__file__).resolve().parents[2]
DATA_DIR = BASE_DIR / "example_data"
RESULTS_DIR = BASE_DIR / "results"

# Input and output files
TREE_FILE = DATA_DIR / "SpeciesTree_rooted.txt"
OUTPUT_FILE = RESULTS_DIR / "taxa_list.txt"


def main():

    if not TREE_FILE.exists():
        raise FileNotFoundError(f"Tree file not found: {TREE_FILE}")

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # Read the phylogenetic tree
    tree = Phylo.read(TREE_FILE, "newick")
    tips = tree.get_terminals()

    # Export terminal taxon labels
    with OUTPUT_FILE.open("w", encoding="utf-8") as output:
        for tip in tips:
            output.write(f"{tip.name}\n")

    print(f"Number of taxa exported: {len(tips)}")
    print(f"Output file: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()

