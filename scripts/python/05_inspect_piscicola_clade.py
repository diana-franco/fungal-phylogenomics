
"""Explore successive ancestral clades surrounding a target taxon."""

from pathlib import Path
import argparse
import csv

from Bio import Phylo


# Project paths
ROOT = Path(__file__).resolve().parents[2]

TREE_FILE = ROOT / "results" / "SpeciesTree_79_renamed.txt"
OUTPUT_FILE = ROOT / "results" / "piscicola_ancestral_clades.csv"


def main():

    # 1. Define command-line arguments
    parser = argparse.ArgumentParser(
        description="Inspect ancestral clades around a target taxon."
    )

    parser.add_argument(
        "--target",
        default="C.piscicola",
        help="Exact name of the target taxon"
    )

    parser.add_argument(
        "--max-taxa",
        type=int,
        default=20,
        help="Stop after the first clade exceeding this size"
    )

    parser.add_argument(
        "--output",
        type=Path,
        default=OUTPUT_FILE,
        help="Output CSV file"
    )

    args = parser.parse_args()

    if args.max_taxa < 1:
        parser.error("--max-taxa must be positive")

    # 2. Check and read the species tree
    if not TREE_FILE.is_file():
        raise FileNotFoundError(f"Tree not found: {TREE_FILE}")

    tree = Phylo.read(TREE_FILE, "newick")

    # 3. Find the target taxon using an exact match
    matches = [
        tip for tip in tree.get_terminals()
        if tip.name == args.target
    ]

    if len(matches) != 1:
        raise ValueError(
            f"Expected one target taxon, found {len(matches)}: "
            f"{args.target}"
        )

    target = matches[0]

    print(f"Target found: {target.name}")

    # 4. Retrieve the path from the root to the target
    path = tree.get_path(target)

    print(f"Number of levels from root: {len(path)}")

    # Include the root and exclude the target itself
    ancestors = [tree.root] + path[:-1] if path else []

    # 5. Explore successive ancestral clades
    rows = []

    print("\nANCESTRAL CLADES")
    print("--------------------------------")

    for level, ancestor in enumerate(
        reversed(ancestors), start=1
    ):

        descendants = [
            tip.name for tip in ancestor.get_terminals()
        ]

        support = ancestor.confidence

        print(f"\nLevel {level}")
        print(f"Number of taxa: {len(descendants)}")
        print(f"Node support: {support}")

        for name in descendants:

            print(f"  - {name}")

            rows.append({
                "target": args.target,
                "ancestral_level": level,
                "clade_size": len(descendants),
                "node_support": support,
                "descendant_taxon": name
            })

        # Stop after the first clade exceeding the threshold
        if len(descendants) > args.max_taxa:
            print("\nClade size threshold exceeded.")
            break

    # 6. Export ancestral clade membership
    args.output.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    with args.output.open(
        "w", newline="", encoding="utf-8"
    ) as csvfile:

        writer = csv.DictWriter(
            csvfile,
            fieldnames=[
                "target",
                "ancestral_level",
                "clade_size",
                "node_support",
                "descendant_taxon"
            ]
        )

        writer.writeheader()
        writer.writerows(rows)

    print("\nAncestral clade inspection completed")
    print(f"Output file: {args.output}")


if __name__ == "__main__":
    main()

