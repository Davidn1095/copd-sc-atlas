# copd-sc-atlas

Code for the analyses in "Navigating the scRNA-seq Landscape in COPD: An Integrative Meta-Analysis and Interactive Atlas for Reproducible Research" (manuscript in preparation).

Published single-cell RNA-seq studies that compare chronic obstructive pulmonary disease (COPD) with controls are searched systematically, and the reporting and availability of 32 of them are audited. The public data of 14 cohorts, from lung parenchyma, distal airway, bronchoalveolar lavage and blood, are processed again from raw reads or count matrices with one pipeline and integrated per tissue. Gene expression, cell-type composition and pathway enrichment are compared between COPD and controls in each cohort, at the donor level, and combined in meta-analyses of the comparisons that share the same tissue sources.

## Explorer

The results can be browsed at https://davidn1095.github.io/copd-sc-atlas/: gene expression on the UMAP of each tissue, differential expression per cell type, pathway enrichment and cell-type composition, for each comparison and for the meta-analyses, with tables to download. Its code is in `explorer/` (see `explorer/README.md`); the built page is published on the `gh-pages` branch.

## Data

| Cohort | Tissue | Source |
|---|---|---|
| Adams 2020 | Lung parenchyma | GEO GSE136831 |
| Bui 2021 | Lung parenchyma | GEO GSE196341 and GSE227136 |
| Huang 2022 | Lung parenchyma | GEO GSE171541 |
| Watanabe 2022 | Lung parenchyma | GEO GSE173896 |
| Li 2023 | Lung parenchyma | GEO GSE227691 |
| Villaseñor-Altamirano 2023 | Lung parenchyma | Zenodo 8393742 |
| Wang 2023 | Lung parenchyma | GEO GSE196638 |
| Zhang 2025 | Lung parenchyma | GEO GSE302339 |
| Kaur 2026 | Lung parenchyma | GEO GSE304561 |
| Lv 2026 | Lung parenchyma | GEO GSE279570 |
| Rustam 2023 | Distal airway | CELLxGENE collection 4f30b962-d49b-4624-a233-64f048cf8632 |
| Liégeois 2022 | Bronchoalveolar lavage | GEO GSE183974 |
| Heo 2025 | Blood | GEO GSE249584 |
| Jiménez-Gracia 2026 | Blood | GEO GSE248688 |

Lv 2026, Villaseñor-Altamirano 2023 and Rustam 2023 are read from the deposited matrices, the other cohorts from matrices realigned from the raw reads. The repository holds the curated inputs: the cohort table (`results/analysis_set.tsv`, `data/curated/cohorts.tsv`), the comparisons and their donors and the cell type annotation (`pipeline_py/inputs/`), the sample metadata of each cohort (`data/*/*/meta/`), and the search, screening and audit tables (`data/curated/`).

## Software

The pipeline was run in the container image `ghcr.io/davidn1095/pulmonary_diseases:2026.12` (digest `sha256:56dcb154f58feef0080cfa163de91274b841977c72b5c22e7bcfe008974bc588`), whose recipe and package versions are in `container/`. A SIF is obtained from it with `apptainer pull copd-sc-atlas.sif docker://ghcr.io/davidn1095/pulmonary_diseases@sha256:56dcb154f58feef0080cfa163de91274b841977c72b5c22e7bcfe008974bc588`. It holds R 4.6.1, Bioconductor 3.23 and Python 3.12. Main packages: scanpy 1.12.4, anndata 0.13.4, scvi-tools 1.5.1, leidenalg 0.12.0, CellTypist 1.7.1, scib-metrics 0.6.1, decoupler 2.2.0, pertpy 1.4.0 (scCODA), decontX 1.10.0, scDblFinder 1.26.9, edgeR 4.10.7, limma 3.68.5, fgsea 1.38.0 and ggplot2 4.0.3. The figures and the explorer data were made in an earlier build of the same recipe (tag 2026.10). Outside the container, 10x libraries were realigned with Cell Ranger 8.0.0 and the reference GRCh38-2024-A, Huang 2022 was realigned with the BD Rhapsody pipeline 2.3, and Figure 2 was assembled with TeX Live 2024.

The scripts in `pipeline_py/` are numbered in the order they run; there is no step 09. Step 00 reads each cohort into one layout, 01 does quality control, ambient RNA correction and doublet detection per cohort, and 02 to 04 integrate, annotate and evaluate each tissue. Step 05 fits differential expression per comparison, 06 combines the comparisons in meta-analyses, 07 runs gene set enrichment, 08 measures the agreement between cohorts and 10 analyses cell-type composition; 06 is also run with `--sensitivity` before 08. `REF_DIR` gives the folder of the Cell Ranger reference, and `pipeline_py/reference/` states which reference files have to be downloaded. Step 07 reads the MSigDB 2025.1 gene sets from `data/references/msigdb/msigdb.2025.1.Hs.rds`, which is not distributed here, and checks them against the MD5 in the file beside it. The scripts in `scripts/` then draw the figures: `fig2_audit.R` Figure 1, `fig3_scheme.tex`, `fig3_atlas.R` and `fig3.tex` Figure 2, `fig5_composition.R` Figure 3, `fig4_genes.R` Figure 4, `fig6_gene_sets.R` Figure 5, `figS_power.R` Figure 6, `fig1_prisma.R` Supplementary Figure S1 and `figS_pathways.R` Supplementary Figure S2.

## Citation

Navigating the scRNA-seq Landscape in COPD: An Integrative Meta-Analysis and Interactive Atlas for Reproducible Research. Manuscript in preparation.
