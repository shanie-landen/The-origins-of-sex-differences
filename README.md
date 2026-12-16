# Code for: The origins of sex-biased gene expression across mammalian tissues

This repository contains the R code used for the analyses and figures in The origins of sex-biased gene expression across mammalian tissues.

## Files

| File | What it does |
|---|---|
| `Heavy_lifting_script_Dec16.R` | Runs the analyses and generates the result files (RDS objects and supplementary tables) that the figures are built from: differential expression (sex effect, gonadal hormone effect, sex chromosome effect, X and Y dosage), cross-species integration with mouse and human data, and supplementary figures and tables. |
| `RMD_file_Dec16.Rmd` | Generates the main figures from the result files produced by the heavy-lifting script. Each chunk loads its inputs from saved files and can be run on its own. |

## Order to run

1. Run `Heavy_lifting_script_Dec16.R` to generate the result files.
2. Knit or run `RMD_file_Dec16.Rmd` to generate the figures.

## Data

- Raw and processed rat RNA-seq data: Gene Expression Omnibus (GEO), accession [GSE number].
- Processed data: Dryad, [DOI].
- Mouse four core genotypes data (public, GEO): lung GSE162853, hippocampus GSE184098, liver GSE202977, spleen GSE244866.
- Human data: GTEx v11.

## Before running

The scripts use a project folder path (`base <- "/pvol/Manuscript-basis_across_tissues"`). Change `base` to the folder where you have placed the data.

## Software

R 4.4.0, Bioconductor 3.20. Main packages: DESeq2, dplyr, tidyr, purrr, ggplot2, patchwork, pheatmap, psych, AnnotationDbi, org.Hs.eg.db, org.Mm.eg.db, writexl, openxlsx, svglite, showtext.

## Contact

[Name, email]
