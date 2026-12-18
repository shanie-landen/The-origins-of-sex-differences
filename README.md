# Code for: The origins of sex-biased gene expression across mammalian tissues

This repository contains the R code used for the analyses and figures in The origins of sex-biased gene expression across mammalian tissues.

## Files

| File | What it does |
|---|---|
| `file_generator.R` | Runs the analyses and generates the result files (RDS objects and supplementary tables) that the figures are built from: differential expression (sex effect, gonadal hormone effect, sex chromosome effect, X and Y dosage), human GTEx and mouse four core genotypes analyses, cross-species integration, and supplementary tables. |
| `figure_generator.RMD` | Generates the main and supplementary figures from the result files produced by `file_generator.R`. Each chunk loads its inputs from saved files and can be run on its own. |
| `MAGMA_pipeline.Rmd` | MAGMA gene-set analysis of human disease GWAS with the rat sex-biased, gonadal hormone effect and sex chromosome effect gene sets (bash and R). Generates the results plotted in Fig. 5G and Table S12. |

Sections of `file_generator.R` and chunks of `figure_generator.RMD` are numbered by the figure panel or supplementary item they produce (e.g. 1A, 3G, S16; Tables S1 to S13). Files generated in a `file_generator.R` section are used in the `figure_generator.RMD` chunk with the same number. Sections 0A to 0D build the shared inputs (rat, mouse and human models, and ortholog maps).

## Order to run

1. Run `file_generator.R` to generate the result files.
2. Run `MAGMA_pipeline.Rmd` to generate the MAGMA results (Fig. 5G, Table S12).
3. Knit or run `figure_generator.RMD` to generate the figures.
4. Run the Table S5 section of `file_generator.R` after chunk S12 of `figure_generator.RMD`, which saves its input.

## Data

- Raw and processed rat RNA-seq data: Gene Expression Omnibus (GEO), accession [GSE number].
- Mouse four core genotypes data (public, GEO): lung GSE162853, hippocampus GSE184098, liver GSE202977, spleen GSE244866.
- Human data: GTEx v11.
- GWAS summary statistics: GWAS Catalog (accessions listed in `MAGMA_pipeline.Rmd` and Table S12).

## Before running

The scripts use a project folder path (`base <- "/pvol/Manuscript-basis_across_tissues"`). Change `base` to the folder where you have placed the data. The GTEx section (0C) of `file_generator.R` and `MAGMA_pipeline.Rmd` use a second folder (`/pvol-FCG/files`); change these paths in the same way.

## Software

R 4.4.0, Bioconductor 3.20. Main packages: DESeq2, dplyr, tidyr, purrr, ggplot2, patchwork, pheatmap, psych, AnnotationDbi, org.Hs.eg.db, org.Mm.eg.db, writexl, openxlsx, svglite, showtext.
MAGMA v1.10 and PLINK 2 for the GWAS analysis.

## Contact

Shanie Landen, shanie.landen@hudson.org.au
