
"""
Extend a taxon mapping from 62 to 79 taxa.

This script preserves existing taxon names and integrates
new isolates into an expanded fungal phylogenomic dataset.
"""

from pathlib import Path
import csv

from Bio import Phylo


# Project paths
ROOT = Path(__file__).resolve().parents[2]

OLD_MAPPING = ROOT / "results" / "mapping_62_taxa.csv"
TREE_79 = ROOT / "example_data" / "SpeciesTree_rooted_79.txt"
OUTPUT_FILE = ROOT / "results" / "mapping_79_taxa.csv"

OUTGROUP = "Plectosphaerella_cucumerina"
PISCICOLA_ID = "NG-A7562_S5_libLAW3871"


def main():

    # 1. Check input files
    for path in (OLD_MAPPING, TREE_79):
        if not path.is_file():
            raise FileNotFoundError(f"Input file not found: {path}")

    # 2. Load the previous taxon mapping
    mapping_62 = {}

    with OLD_MAPPING.open("r", encoding="utf-8") as csvfile:
        reader = csv.DictReader(csvfile)

        for row in reader:
            label = row["tree_label"]

            if label in mapping_62:
                raise ValueError(f"Duplicate identifier: {label}")

            mapping_62[label] = row["display_name"]

    if len(mapping_62) != 62:
        raise ValueError("Expected 62 taxa in the previous mapping")

    # 3. Read the expanded phylogenomic tree
    tree = Phylo.read(TREE_79, "newick")
    tips = tree.get_terminals()
    labels = [tip.name for tip in tips]

    if len(tips) != 79:
        raise ValueError(f"Expected 79 taxa, found {len(tips)}")

    if any(not label for label in labels):
        raise ValueError("Missing taxon identifiers")

    if len(set(labels)) != len(labels):
        raise ValueError("Duplicate tree identifiers detected")

    # 4. Build the expanded mapping
    rows = []

    for tip in tips:

        tree_label = tip.name

        if tree_label in mapping_62:
            display_name = mapping_62[tree_label]
            status = "old"

        elif tree_label == OUTGROUP:
            display_name = OUTGROUP
            status = "outgroup"

        elif tree_label == PISCICOLA_ID:
            display_name = "C.piscicola"
            status = "new"

        else:
            display_name = tree_label.split("_libLAW")[0]
            status = "new"

        rows.append({
            "tree_label": tree_label,
            "display_name": display_name,
            "status": status
        })

    # 5. Validate the expanded mapping
    display_names = [row["display_name"] for row in rows]

    if len(set(display_names)) != len(display_names):
        raise ValueError("Duplicate display names detected")

    if sum(row["status"] == "outgroup" for row in rows) != 1:
        raise ValueError("Expected exactly one outgroup")

    if "C.piscicola" not in display_names:
        raise ValueError("C. piscicola not found in the mapping")

    missing_old = set(mapping_62) - set(labels)

    if missing_old:
        print("Previous taxa absent from the expanded tree:")
        for label in sorted(missing_old):
            print(f"  - {label}")

    # 6. Export the validated mapping
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

    with OUTPUT_FILE.open(
        "w", newline="", encoding="utf-8"
    ) as csvfile:

        writer = csv.DictWriter(
            csvfile,
            fieldnames=["tree_label", "display_name", "status"]
        )

        writer.writeheader()
        writer.writerows(rows)

    # 7. Report summary statistics
    old_count = sum(row["status"] == "old" for row in rows)
    new_count = sum(row["status"] == "new" for row in rows)
    outgroup_count = sum(row["status"] == "outgroup" for row in rows)

    print("Mapping validation passed")
    print(f"Total taxa: {len(rows)}")
    print(f"Old taxa: {old_count}")
    print(f"New isolates: {new_count}")
    print(f"Outgroup: {outgroup_count}")
    print(f"Output: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()

