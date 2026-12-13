
This repository contains the custom bioinformatics and statistical analysis scripts accompanying the manuscript:

> **Single-cell and subcellular-resolution spatial transcriptomics reveal niche remodeling in the aging mouse ovary**  


---

## Overview

We paired whole-cell single-cell RNA sequencing (scRNA-seq) with 10x Genomics Xenium Prime 5,001-gene spatial transcriptomics at subcellular resolution in young (2–3 months) and aged (10–12 months) mouse ovaries, complemented by an exploratory scRNA-seq dataset from high- and low-fertility dairy cows. The codebase covers:

- **Single-cell atlas construction (`single_cell/`)**: Adaptive MAD-based quality control, ambient RNA decontamination (`SoupX`), doublet removal (`scDblFinder`), Seurat v5 CCA integration, reference-anchored and `SingleR` label transfer, differential expression, pathway enrichment, cell-type prioritization (`Augur` and HVG coefficient of variation), granulosa trajectory and branch analysis (`Monocle 2` BEAM and `Scanpy` diffusion pseudotime), regulon inference (`pySCENIC`), intercellular communication (`CellChat`), linear mixed-effects modeling (`lme4`), and cross-species bovine ovarian communication profiling.
- **Subcellular spatial transcriptomics (`spatial/`)**: Xenium section loading and `spacexr`/RCTD cell-type deconvolution, `scVI` latent embedding, `Squidpy` Delaunay neighborhood enrichment, `CellCharter` spatial niche modeling, joint transcriptomic-spatial hierarchical clustering, nuclear-versus-cytoplasmic mRNA localization tests, marker-supported in situ follicle identification, blinded multi-model morphological staging with full-resolution (`0.2125 μm/px`) quantitative morphological adjudication, concentric radial granulosa profiling, spatially constrained `CellChat` inference, and virtual `Igf1r` perturbation (`scTenifoldKnk`).

---

## Data Availability

- **Mouse ovarian scRNA-seq**: NCBI Gene Expression Omnibus (GEO) accession **GSE336179**
- **Mouse ovarian 10x Xenium Prime 5K spatial transcriptomics**: NCBI GEO accession **GSE336592**
- **Bovine ovarian scRNA-seq**: NCBI BioProject accession **PRJNA1575930**
- **External mouse ovarian reference dataset**: NCBI GEO accession **GSE232309**

---

## Repository Layout and Manuscript Mapping

```text
.
├── README.md
├── single_cell/
│   ├── 01_quality_control_and_annotation/       (4 R scripts)
│   ├── 02_differential_expression_and_enrichment/ (2 R scripts)
│   ├── 03_trajectory/                           (2 R scripts, 1 Jupyter notebook)
│   ├── 04_gene_regulatory_networks/             (2 R scripts, 1 Jupyter notebook, 2 shell scripts)
│   ├── 05_subcluster_and_aging/                 (3 R scripts)
│   ├── 06_composition_and_neighborhood/         (2 R scripts, 1 Jupyter notebook)
│   ├── 07_cell_communication/                   (3 R scripts)
│   └── 08_external_validation/                  (2 R scripts)
└── spatial/
    ├── 01_xenium_preprocessing/                 (1 R script)
    ├── 02_scvi_and_neighborhood/                (1 R script, 2 Jupyter notebooks)
    ├── 03_cellcharter_niches/                   (1 R script, 1 Jupyter notebook)
    ├── 04_spatial_structure_and_communication/  (2 R scripts)
    ├── 05_follicle_candidates_and_radial_profiles/ (2 R scripts, 5 Python scripts)
    ├── 06_subcellular_and_stage_qc/             (2 R scripts)
    ├── 07_genetic_perturbation_and_tests/       (3 R scripts)
    └── ai_review/                               (1 Markdown protocol prompt, 1 Python script)
```



