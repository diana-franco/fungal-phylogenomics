# Fungal Phylogenomics

**Diana Franco | Computational Genomics Portfolio — Project 01**

Phylogenomic analysis of fungal plant pathogens within the genus *Colletotrichum*, with a particular focus on the *destructivum* species complex.

## Scientific background

Species identification within the genus *Colletotrichum* remains challenging due to the close evolutionary relationships between species and the diversity of fungal lineages associated with plant diseases.

This project explores genome-scale phylogenetic relationships through two complementary analyses, combining research conducted during my MSc internship at INRAE (IGEPP) and subsequent independent research.

## 1. Phylogenomic placement of two local isolates

### Biological question

What is the phylogenetic position of two fungal isolates (c23303msp2 and c2466p11), collected from winter pea crops in France, within the *Colletotrichum destructivum* species complex?

### Approach

- Orthology inference using OrthoFinder.
- Genome-scale phylogenetic analysis.
- Tree rooting using *Plectosphaerella cucumerina* as an outgroup.
- Phylogenetic tree visualization and species complex annotation in R.

The original tree contains 63 taxa, including the outgroup, which was subsequently removed from the displayed tree for visualization purposes.

### Main result

The two local isolates form a distinct clade within the *destructivum* species complex, supporting further investigation of their taxonomic identity.

![Phylogenomic placement of local isolates](results/Phylogenomics_local_isolates_reproduced.svg)

## 2. Extended phylogenomic analysis and taxonomic investigation

### Independent research

Following my MSc internship, I independently extended the genomic dataset by incorporating 16 additional genomes, resulting in a panel of 79 taxa.

### Biological questions

- Could the two local isolates be closely related to *Colletotrichum piscicola*?
- Does *C. piscicola* belong to the same phylogenetic clade as the reference species of the *destructivum* complex?

### Approach

- Extension of the genomic dataset.
- Orthology-based phylogenomic analysis.
- Taxonomic label standardization using Python.
- Phylogenetic tree manipulation and visualization in R.
- Most recent common ancestor (MRCA) analysis.
- Investigation of newly incorporated isolates and divergent lineages.

### Global phylogenomic tree

![Extended phylogenomic tree](results/Phylogenomics_79_general_reproduced.svg)

### Focus on the destructivum complex

![Phylogenetic placement of C. piscicola](results/Phylogenomics_piscicola_zoom_reproduced.svg)

### Main result

The inferred topology places *C. piscicola* as a sister lineage to the sampled *destructivum* clade rather than within the clade containing the two local isolates.

The expanded dataset also reveals additional isolates closely related to the two local isolates.

These observations provide a basis for further taxonomic and comparative genomic investigations.

## Computational workflow

```mermaid
flowchart TD
    A["Fungal proteome datasets"] --> B["Orthology inference - OrthoFinder"]
    B --> C["Species tree inference"]

    C --> D["Analysis I - 63 taxa"]
    C --> E["Analysis II - 79 taxa"]

    D --> F["Outgroup removal for visualization - 62 taxa"]
    F --> G["Phylogenomic placement of two local isolates"]

    E --> H["Extended genomic panel"]
    H --> I["MRCA-based investigation of C. piscicola"]

    G --> J["Phylogenomic visualization - R / ggtree"]
    I --> J

    J --> K["Reproducible outputs - Quarto / HTML / SVG"]

    style D fill:#FBE5E1,stroke:#E64B35,color:#333
    style F fill:#FBE5E1,stroke:#E64B35,color:#333
    style G fill:#FBE5E1,stroke:#E64B35,color:#333
    style E fill:#E1F3EE,stroke:#00A087,color:#333
    style H fill:#E1F3EE,stroke:#00A087,color:#333
    style I fill:#E1F3EE,stroke:#00A087,color:#333
```

### Key computational steps

1. Orthology inference and species tree reconstruction.
2. Taxonomic identifier mapping and standardization.
3. Phylogenetic tree inspection and rooting.
4. Clade identification and MRCA analysis.
5. Scientific visualization and figure export.
6. Reproducible reporting using Quarto.

## Tools and technologies

| Tool | Application |
| --- | --- |
| OrthoFinder | Orthology inference and species trees |
| Python / Biopython | Tree processing and identifier mapping |
| R / ape | Phylogenetic analysis |
| ggtree / ggplot2 | Scientific visualization |
| dplyr / readr | Data manipulation |
| Quarto | Reproducible reporting |
| Linux / WSL | Computational environment |
| Git / GitHub | Version control |

## Repository structure

```text
fungal-phylogenomics/
├── example_data/
├── scripts/
│   └── R/
│       ├── phylo_local_isolates.qmd
│       └── phylo_79.qmd
├── results/
├── workflows/
├── requirements.txt
├── requirements_R.csv
├── sessionInfo_R.txt
├── quarto_version.txt
└── README.md
```


## Orthologue datasets

The repository includes orthogroup identifiers from the two phylogenomic analyses.

| Analysis | Dataset | Number of orthogroups |
|---|---|---:|
| Initial phylogenomic analysis (63 taxa) | [Single-copy orthologues](example_data/Run2_SingleCopyOrthologues.txt) | 479 |
| Extended phylogenomic analysis (79 taxa) | [Orthogroups used for concatenated alignment](example_data/single_copy_orthologues/RunJul15_Orthogroups_for_concatenated_alignment.txt) | 598 |

These files document orthogroup selection and support methodological transparency. They contain orthogroup identifiers rather than protein sequences or multiple sequence alignments.


## Reproducibility

The Quarto notebooks reproduce the downstream phylogenetic analyses and visualizations from existing species trees.

From the repository root, run:

```bash
quarto render scripts/R/phylo_local_isolates.qmd
quarto render scripts/R/phylo_79.qmd
```

Software versions and dependencies are documented in the accompanying environment files.

## Limitations and perspectives

Bootstrap support values are not available in the species tree files used for these visualizations. Therefore, the biological interpretations are based on the inferred tree topology and should be further evaluated through statistical branch support and complementary taxonomic analyses.

## Research context

The initial analysis was conducted during my MSc internship at INRAE, within the IGEPP research unit. The extended phylogenomic investigation was subsequently pursued independently.

## Author

**Diana Franco**

MSc in Biology and Agricultural Sciences

Research interests: evolutionary genomics, comparative genomics, fungal plant pathogens, mobile genetic elements and genome plasticity.

