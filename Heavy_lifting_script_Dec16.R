#Heavy-lifting script
#Heavy-lifting script
# 1. Build full dds object (all tissues), sample QC, and final dds ####
library(DESeq2)
library(dplyr)
library(purrr)
library(tibble)

#load megas
pheno_data <- readRDS("/pvol/Manuscript-basis_across_tissues/FILES_FINAL/full_files_with_ovary_data/pheno_mega_267.RDS")
raw_counts <- readRDS("/pvol/Manuscript-basis_across_tissues/FILES_FINAL/full_files_with_ovary_data/raw_counts_mega_267.RDS") #muscle

all(pheno_data$rownames == colnames(raw_counts)) 
pheno_data$chromosomes=factor(pheno_data$chromosomes,levels=c("XX","XXY","XO","XY","XYY"))


dds <- DESeqDataSetFromMatrix(countData = raw_counts,
                              colData   = pheno_data,
                              design    = ~ 1) #linear model doesnt yet matter

# Drop genes that are all-zero everywhere 
dds <- dds[rowSums(counts(dds)) > 0, ]

# annotate 
annotation <- read.delim(
  "/pvol/Manuscript-basis_across_tissues/RN_8_anno.tsv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

anno_sub <- annotation[, c("Symbol", "Chromosome", "Name", "Gene ID", "Gene Type")]

anno_collapsed <- anno_sub %>%
  group_by(Symbol) %>%
  summarise(
    Chromosome  = paste(unique(Chromosome), collapse = ", "),
    Name        = paste(unique(Name), collapse = ", "),
    `Gene ID`   = paste(unique(`Gene ID`), collapse = ", "),
    `Gene Type` = paste(unique(`Gene Type`), collapse = ", "),
    .groups = "drop"
  ) %>%
  as.data.frame()

rownames(anno_collapsed) <- anno_collapsed$Symbol

matched <- anno_collapsed[match(rownames(dds), anno_collapsed$Symbol),
                          c("Chromosome", "Name", "Gene ID", "Gene Type")]

mcols(dds)$Chromosome <- matched$Chromosome
mcols(dds)$Name       <- matched$Name
mcols(dds)$GeneID     <- matched$`Gene ID`
mcols(dds)$GeneType   <- matched$`Gene Type`

# Sample QC (per tissue): library size, Xist vs number of X, Y genes vs number of Y, similarity to own tissue
y_genes_qc <- c("Uty", "Kdm5d", "Ddx3y", "Eif2s3y")

qc <- map_dfr(unique(as.character(dds$tissue)), function(tiss) {
  d  <- estimateSizeFactors(dds[, dds$tissue == tiss])
  nc <- counts(d, normalized = TRUE)
  cd <- as.data.frame(colData(d))
  nX <- as.numeric(as.character(cd$numbX))
  nY <- as.numeric(as.character(cd$numbY))
  xist  <- nc["Xist", ]
  ysum  <- colSums(nc[intersect(y_genes_qc, rownames(nc)), , drop = FALSE])
  lg    <- log2(nc[rowMeans(nc) > 10, ] + 1)
  r_tis <- apply(lg, 2, function(s) cor(s, apply(lg, 1, median), method = "spearman"))
  tibble(sample = colnames(d), tissue = tiss, group = as.character(cd$group), numbX = nX, numbY = nY,
         lib_M = round(colSums(counts(d)) / 1e6, 2),
         xist = round(xist), xist_ref = round(median(xist[nX >= 2])),
         y_genes = round(ysum), y_ref = round(median(ysum[nY >= 1])),
         cor_to_tissue = round(r_tis, 3))
}) %>%
  group_by(tissue) %>%
  mutate(cor_z = round((cor_to_tissue - median(cor_to_tissue)) / mad(cor_to_tissue), 1)) %>%
  ungroup() %>%
  mutate(low_lib       = lib_M < 5,
         xist_mismatch = (numbX >= 2 & xist < 0.1 * xist_ref) | (numbX == 1 & xist > 0.1 * xist_ref),
         y_mismatch    = (numbY >= 1 & y_genes < 0.1 * y_ref) | (numbY == 0 & y_genes > 0.1 * y_ref),
         cor_outlier   = cor_z < -5,
         flagged       = low_lib | xist_mismatch | y_mismatch | cor_outlier)

message("Samples flagged by QC: ", sum(qc$flagged, na.rm = TRUE))
print(as.data.frame(filter(qc, flagged)))

# Remove samples that failed QC (listed explicitly, with reason)
failed_samples <- c("L_10_XX_F")   # failed library: 0.41M reads vs ~30M; Xist and Y genes undetectable
dds <- dds[, !colnames(dds) %in% failed_samples]
message("Removed ", length(failed_samples), " sample(s); ", ncol(dds), " remain")

# Save the full annotated, UNFILTERED dds (all tissues, incl. ovary)
saveRDS(dds, "/pvol/Manuscript-basis_across_tissues/FILES_FINAL/full_files_with_ovary_data/dds_annotated_266.RDS")

#remove ovary samples and save that RDS, counts, and pheno
dds <- readRDS(file.path("/pvol/Manuscript-basis_across_tissues/FILES_FINAL/full_files_with_ovary_data", "dds_annotated_266.RDS"))
dds <- dds[, dds$tissue != "ovary"]                 # ovary not analysed
dds <- dds[rowSums(counts(dds)) > 0, ]              # drop genes now all-zero
message("Kept ", ncol(dds), " samples, ", nrow(dds), " genes")

fac_cols <- c("batch", "generation", "chromosomes", "gonads", "group")
for (col in fac_cols) colData(dds)[[col]] <- factor(colData(dds)[[col]])

sapply(as.data.frame(colData(dds))[, fac_cols], levels)   # check the levels of each

saveRDS(dds,                           file.path("/pvol/Manuscript-basis_across_tissues/FILES_FINAL", "dds_annotated_final.RDS"))
saveRDS(as.data.frame(colData(dds)),   file.path("/pvol/Manuscript-basis_across_tissues/FILES_FINAL", "pheno_final.RDS"))
saveRDS(counts(dds),                   file.path("/pvol/Manuscript-basis_across_tissues/FILES_FINAL", "raw_counts_final.RDS"))
# 2. Identify sex-biased genes from WT comparison ####
# Subset to XX and XY only WT (excluding XYY_batch), run each tissue separately and filter low count genes separately
# Covariates: generation and batch where they vary within a tissue
library(DESeq2)
library(writexl)
library(qvalue)

base <- "/pvol/Manuscript-basis_across_tissues"

# load dds
dds <- readRDS(file.path(base, "FILES_FINAL/dds_annotated_final.RDS"))

tissues <- c("kidney", "muscle", "lung", "substantia nigra", "PFC", "spleen")

sex_effect_by_tissue <- lapply(tissues, function(tiss) {
  message("\n==== Processing WT sex effect: ", tiss, " ====")
  
  # Subset to WT XX females (O) and WT XY males (T), this tissue only, excluding XYY_batch
  keep_wt <- colData(dds)$tissue == tiss & colData(dds)$batch != "XYY_batch" &
    ((colData(dds)$chromosomes == "XX" & colData(dds)$gonads == "O") |
       (colData(dds)$chromosomes == "XY" & colData(dds)$gonads == "T"))
  
  dds_tiss <- dds[, keep_wt]
  
  colData(dds_tiss)$sex        <- factor(ifelse(colData(dds_tiss)$gonads == "O", "XX_F", "XY_M"), levels = c("XX_F", "XY_M"))
  colData(dds_tiss)$generation <- droplevels(factor(as.character(colData(dds_tiss)$generation)))
  colData(dds_tiss)$batch      <- droplevels(factor(as.character(colData(dds_tiss)$batch)))
  
  message(tiss, " — generations: ", nlevels(colData(dds_tiss)$generation), " | batches: ", nlevels(colData(dds_tiss)$batch))
  
  # Per-tissue, per-group low-count filtering
  group_sizes <- table(colData(dds_tiss)$sex)
  smallestGroupSize <- min(group_sizes)
  keep <- rowSums(counts(dds_tiss) >= 10) >= smallestGroupSize
  dds_tiss <- dds_tiss[keep, ]
  message(tiss, " — genes retained after filtering: ", nrow(dds_tiss))
  
  # Design: generation and batch where they vary, then sex
  covars <- c(if (nlevels(dds_tiss$generation) > 1) "generation", if (nlevels(dds_tiss$batch) > 1) "batch")
  design(dds_tiss) <- as.formula(paste("~", paste(c(covars, "sex"), collapse = " + ")))
  message(tiss, " — final design: ", deparse(design(dds_tiss)))
  
  dds_tiss <- DESeq(dds_tiss)
  
  res_wt <- results(dds_tiss, contrast = c("sex", "XY_M", "XX_F"))
  
  # Attach annotation (already in mcols, carried through subsetting)
  anno_cols <- as.data.frame(mcols(dds_tiss)[, c("Chromosome", "Name", "GeneID", "GeneType")])
  rownames(anno_cols) <- rownames(dds_tiss)
  res_wt <- cbind(as.data.frame(res_wt), anno_cols[rownames(res_wt), ])
  
  sb_genes <- rownames(res_wt)[which(!is.na(res_wt$padj) & res_wt$padj < 0.05)]
  message(tiss, " — sex-biased genes: ", length(sb_genes), " / ", sum(!is.na(res_wt$pvalue)), " tested")
  
  if (length(sb_genes) < 10) {
    message("Too few sex-biased genes in ", tiss, " — skipping")
    return(NULL)
  }
  
  list(dds = dds_tiss, res_wt = res_wt, sb_genes = sb_genes,
       design_used = deparse(design(dds_tiss)))
})

names(sex_effect_by_tissue) <- tissues
sex_effect_by_tissue <- sex_effect_by_tissue[!sapply(sex_effect_by_tissue, is.null)]

# Summary: design, animals, sex-biased genes and estimated % of genes with a sex effect (pi1) per tissue
summary_designs <- do.call(rbind, lapply(names(sex_effect_by_tissue), function(t) {
  x  <- sex_effect_by_tissue[[t]]
  p  <- x$res_wt$pvalue[!is.na(x$res_wt$padj)]
  n_tested <- length(p)
  data.frame(tissue       = t,
             design       = x$design_used,
             n_XX_F       = sum(x$dds$sex == "XX_F"),
             n_XY_M       = sum(x$dds$sex == "XY_M"),
             genes_tested = n_tested,
             n_sb_genes   = length(x$sb_genes),
             pct_sb_genes = round(100 * length(x$sb_genes) / n_tested, 1),
             pi1_pct      = round(100 * (1 - pi0est(p)$pi0), 1))
}))
summary_designs

# Save final results
saveRDS(sex_effect_by_tissue, file.path(base, "R_markdown/sex_effect_by_tissue.RDS"))

# README sheet for the supplementary file
readme <- data.frame(Item = c(
  "Title",
  "Description",
  "Animals",
  "Model",
  "Gene filtering",
  "Significance",
  "Effect direction",
  "pi1",
  "",
  "SHEETS",
  "summary",
  paste0(names(sex_effect_by_tissue), collapse = ", "),
  "",
  "COLUMNS: summary",
  "tissue", "design", "n_XX_F", "n_XY_M", "genes_tested", "n_sb_genes", "pct_sb_genes", "pi1_pct",
  "",
  "COLUMNS: tissue sheets",
  "gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
  "Chromosome", "Name", "GeneID", "GeneType"
), Description = c(
  "Supplementary Table SX. Sex-biased genes in rat tissues (wild-type XX females vs XY males)",
  "Genes differentially expressed between wild-type XX ovary-bearing females and XY testis-bearing males, analysed separately in each tissue with DESeq2.",
  "Wild-type XX females and XY males per tissue; animals sequenced in the XYY batch were excluded because, within that batch, sex was completely confounded with breeding generation.",
  "Per tissue: ~ generation + batch + sex, including generation and/or batch only where they varied within the tissue (see 'design' in the summary sheet).",
  "Genes were retained if they had >= 10 counts in at least as many samples as the smaller sex group within the tissue.",
  "Sex-biased genes: Benjamini-Hochberg adjusted p-value (padj) < 0.05.",
  "log2FoldChange > 0: higher in XY males; < 0: higher in XX females (contrast XY_M vs XX_F).",
  "Estimated proportion of tested genes with a sex effect, 1 - pi0, estimated from the p-value distribution of all tested genes (qvalue::pi0est).",
  "",
  "",
  "Per-tissue model, sample sizes, number of sex-biased genes and pi1.",
  "One sheet per tissue listing sex-biased genes (padj < 0.05), ordered by padj.",
  "",
  "",
  "Tissue analysed.",
  "DESeq2 design formula used for the tissue.",
  "Number of XX female samples in the model.",
  "Number of XY male samples in the model.",
  "Number of genes tested (passed filtering and received an adjusted p-value).",
  "Number of sex-biased genes (padj < 0.05).",
  "Sex-biased genes as a percentage of genes tested.",
  "Estimated percentage of tested genes with a sex effect (pi1 x 100), independent of the significance threshold.",
  "",
  "",
  "Gene symbol (rat, GRCr8).",
  "Mean of normalized counts across all samples in the tissue.",
  "log2 fold change, XY males vs XX females.",
  "Standard error of the log2 fold change.",
  "Wald test statistic.",
  "Wald test p-value.",
  "Benjamini-Hochberg adjusted p-value.",
  "Chromosome location of the gene.",
  "Gene name.",
  "NCBI Gene ID.",
  "Gene type (e.g. protein-coding, lncRNA)."
))

sb_sheets <- lapply(sex_effect_by_tissue, function(x) {
  r <- x$res_wt[x$sb_genes, ]
  data.frame(gene = rownames(r), r[order(r$padj), ], row.names = NULL)
})
write_xlsx(c(list(README = readme, summary = summary_designs), sb_sheets),
           file.path(base, "SUPP_material/TableSX_rat_DEGs.xlsx"))

# 3. GHE and SCE among sex-biased genes ####
library(DESeq2)
library(dplyr)

base <- "/pvol/Manuscript-basis_across_tissues"

# Load final annotated dds and the final WT sex-biased gene lists
dds <- readRDS(file.path(base, "FILES_FINAL/dds_annotated_final.RDS"))
sex_effect_by_tissue <- readRDS(file.path(base, "R_markdown/sex_effect_by_tissue.RDS"))

# Only run GHE/SCE for tissues that actually had a valid WT sex-effect result
tissues <- names(sex_effect_by_tissue)

GHE_SCE_sbgenes_by_tissue <- lapply(tissues, function(tiss) {
  message("\n==== Processing GHE/SCE (restricted to sb_genes): ", tiss, " ====")
  
  sb_genes <- sex_effect_by_tissue[[tiss]]$sb_genes
  message(tiss, " — querying ", length(sb_genes), " WT sex-biased genes")
  
  # Subset to this tissue, XX and XY chromosomes only (drops XO, XXY, etc.), excluding XYY_batch,
  # keeping BOTH gonad types so all 4 combinations are available: XX_O, XX_T, XY_O, XY_T
  keep_fcg <- colData(dds)$tissue == tiss & colData(dds)$chromosomes %in% c("XX", "XY") &
    colData(dds)$batch != "XYY_batch"
  keep_fcg <- !is.na(keep_fcg) & keep_fcg
  
  dds_tiss <- dds[, keep_fcg]
  
  colData(dds_tiss)$chromosomes <- droplevels(factor(as.character(colData(dds_tiss)$chromosomes)))
  colData(dds_tiss)$gonads      <- droplevels(factor(as.character(colData(dds_tiss)$gonads)))
  colData(dds_tiss)$generation  <- droplevels(factor(as.character(colData(dds_tiss)$generation)))
  colData(dds_tiss)$batch       <- droplevels(factor(as.character(colData(dds_tiss)$batch)))
  
  n_gonad <- nlevels(colData(dds_tiss)$gonads)
  n_chrom <- nlevels(colData(dds_tiss)$chromosomes)
  n_gen   <- nlevels(colData(dds_tiss)$generation)
  n_batch <- nlevels(colData(dds_tiss)$batch)
  
  message(tiss, " — [GHE/SCE subset] generations: ", n_gen, " | batches: ", n_batch)
  message(tiss, " — sample composition:")
  print(table(colData(dds_tiss)$gonads, colData(dds_tiss)$chromosomes, colData(dds_tiss)$generation))
  
  if (n_gonad < 2 || n_chrom < 2) {
    message(tiss, " — missing gonad or chromosome variation (n_gonad=", n_gonad,
            ", n_chrom=", n_chrom, "). Skipping.")
    return(NULL)
  }
  
  # Filtering: use the 4-way group (gonads x chromosomes) for smallest-group-size filter
  group4 <- interaction(colData(dds_tiss)$gonads, colData(dds_tiss)$chromosomes, drop = TRUE)
  smallestGroupSize <- min(table(group4))
  keep <- rowSums(counts(dds_tiss) >= 10) >= smallestGroupSize
  dds_tiss <- dds_tiss[keep, ]
  message(tiss, " — genes retained after filtering: ", nrow(dds_tiss))
  
  # Make sure sb_genes are actually present after filtering — some may have dropped out
  sb_genes_present <- intersect(sb_genes, rownames(dds_tiss))
  message(tiss, " — sb_genes surviving filter: ", length(sb_genes_present), " / ", length(sb_genes))
  
  if (length(sb_genes_present) == 0) {
    message(tiss, " — no sb_genes survived filtering. Skipping.")
    return(NULL)
  }
  
  # Design: generation and batch where they vary, then gonads + chromosomes (same rule as the sex-effect analysis)
  covars <- c(if (n_gen > 1) "generation", if (n_batch > 1) "batch")
  design(dds_tiss) <- as.formula(paste("~", paste(c(covars, "gonads", "chromosomes"), collapse = " + ")))
  message(tiss, " — final design: ", deparse(design(dds_tiss)))
  
  # Dispersion/size factors estimated on the FULL filtered gene set (correct statistical practice),
  # but Wald test results will be subset to sb_genes only afterward
  dds_tiss <- DESeq(dds_tiss)
  
  res_GHE_all <- results(dds_tiss, contrast = c("gonads", "T", "O"))
  res_SCE_all <- results(dds_tiss, contrast = c("chromosomes", "XY", "XX"))
  
  # Subset results to sb_genes only, and re-adjust p-values within that subset
  res_GHE <- as.data.frame(res_GHE_all[sb_genes_present, ])
  res_SCE <- as.data.frame(res_SCE_all[sb_genes_present, ])
  
  res_GHE$padj <- p.adjust(res_GHE$pvalue, method = "BH")
  res_SCE$padj <- p.adjust(res_SCE$pvalue, method = "BH")
  
  # Attach annotation
  anno_cols <- as.data.frame(mcols(dds_tiss)[sb_genes_present, c("Chromosome", "Name", "GeneID", "GeneType")])
  rownames(anno_cols) <- sb_genes_present
  res_GHE <- cbind(res_GHE, anno_cols[rownames(res_GHE), ])
  res_SCE <- cbind(res_SCE, anno_cols[rownames(res_SCE), ])
  
  GHE_DEGs <- rownames(res_GHE)[which(!is.na(res_GHE$padj) & res_GHE$padj < 0.05)]
  SCE_DEGs <- rownames(res_SCE)[which(!is.na(res_SCE$padj) & res_SCE$padj < 0.05)]
  
  message(tiss, " — of ", length(sb_genes_present), " sb_genes: ",
          length(GHE_DEGs), " GHE, ", length(SCE_DEGs), " SCE, ",
          length(intersect(GHE_DEGs, SCE_DEGs)), " both")
  
  list(dds = dds_tiss,
       res_GHE = res_GHE, res_SCE = res_SCE,
       GHE_DEGs = GHE_DEGs, SCE_DEGs = SCE_DEGs,
       sb_genes_queried = sb_genes_present,
       design_used = deparse(design(dds_tiss)))
})

names(GHE_SCE_sbgenes_by_tissue) <- tissues
GHE_SCE_sbgenes_by_tissue <- GHE_SCE_sbgenes_by_tissue[!sapply(GHE_SCE_sbgenes_by_tissue, is.null)]

saveRDS(GHE_SCE_sbgenes_by_tissue, file.path(base, "R_markdown/GHE_SCE_sbgenes_by_tissue.RDS"))


# 4. X- and Y-chromosome dosage effects among prior SCE genes ####
# All genotypes per tissue; generation and batch combined into one factor,
# since the two cannot be estimated separately
library(DESeq2)

base <- "/pvol/Manuscript-basis_across_tissues"

dds <- readRDS(file.path(base, "FILES_FINAL/dds_annotated_final.RDS"))
GHE_SCE_sbgenes_by_tissue <- readRDS(file.path(base, "R_markdown/GHE_SCE_sbgenes_by_tissue.RDS"))

tissues <- names(GHE_SCE_sbgenes_by_tissue)

XY_dosage_sbSCE_by_tissue <- lapply(tissues, function(tiss) {
  message("\n==== X/Y dosage on SCE genes: ", tiss, " ====")
  
  candidate_genes <- GHE_SCE_sbgenes_by_tissue[[tiss]]$SCE_DEGs
  message(tiss, " — candidate SCE genes: ", length(candidate_genes))
  
  if (length(candidate_genes) == 0) {
    message(tiss, " — no SCE genes to test. Skipping.")
    return(NULL)
  }
  
  # Keep ALL sex chromosome genotypes present in this tissue (not just XX/XY)
  keep_all <- colData(dds)$tissue == tiss
  keep_all <- !is.na(keep_all) & keep_all
  dds_tiss <- dds[, keep_all]
  
  colData(dds_tiss)$gonads    <- droplevels(factor(as.character(colData(dds_tiss)$gonads)))
  colData(dds_tiss)$gen_batch <- droplevels(interaction(colData(dds_tiss)$generation, colData(dds_tiss)$batch, drop = TRUE))
  colData(dds_tiss)$numbX     <- as.numeric(as.character(colData(dds_tiss)$numbX))
  colData(dds_tiss)$numbY     <- as.numeric(as.character(colData(dds_tiss)$numbY))
  
  message(tiss, " — genotype x generation.batch:")
  print(table(colData(dds_tiss)$group, colData(dds_tiss)$gen_batch))
  
  # Filtering: smallest gonad x chromosome-genotype cell size
  group_cells <- interaction(colData(dds_tiss)$gonads, colData(dds_tiss)$chromosomes, drop = TRUE)
  smallestGroupSize <- min(table(group_cells))
  keep <- rowSums(counts(dds_tiss) >= 10) >= smallestGroupSize
  dds_tiss <- dds_tiss[keep, ]
  message(tiss, " — genes retained after filtering: ", nrow(dds_tiss))
  
  candidate_genes_present <- intersect(candidate_genes, rownames(dds_tiss))
  message(tiss, " — candidate genes surviving filter: ", length(candidate_genes_present), " / ", length(candidate_genes))
  
  if (length(candidate_genes_present) == 0) {
    message(tiss, " — no candidate genes survived filtering. Skipping.")
    return(NULL)
  }
  
  # Design: generation x batch (where it varies) + X count + Y count + gonads
  covars <- if (nlevels(colData(dds_tiss)$gen_batch) > 1) "gen_batch" else character(0)
  design(dds_tiss) <- as.formula(paste("~", paste(c(covars, "numbX", "numbY", "gonads"), collapse = " + ")))
  message(tiss, " — final design: ", deparse(design(dds_tiss)))
  
  # Dispersion estimated on the FULL filtered gene set
  dds_tiss <- DESeq(dds_tiss)
  message(tiss, " — available coefficients: ", paste(resultsNames(dds_tiss), collapse = ", "))
  
  res_X_all <- results(dds_tiss, name = "numbX")
  res_Y_all <- results(dds_tiss, name = "numbY")
  
  # Subset to candidate SCE genes only, re-adjust p-values within that subset
  res_X <- as.data.frame(res_X_all[candidate_genes_present, ])
  res_Y <- as.data.frame(res_Y_all[candidate_genes_present, ])
  
  res_X$padj_SCE_subset <- p.adjust(res_X$pvalue, method = "BH")
  res_Y$padj_SCE_subset <- p.adjust(res_Y$pvalue, method = "BH")
  
  X_DEGs <- rownames(res_X)[which(!is.na(res_X$padj_SCE_subset) & res_X$padj_SCE_subset < 0.05)]
  Y_DEGs <- rownames(res_Y)[which(!is.na(res_Y$padj_SCE_subset) & res_Y$padj_SCE_subset < 0.05)]
  
  message(tiss, " — of ", length(candidate_genes_present), " SCE genes: ",
          length(X_DEGs), " X-dosage, ", length(Y_DEGs), " Y-dosage, ",
          length(intersect(X_DEGs, Y_DEGs)), " both")
  
  # Attach annotation
  anno_cols <- as.data.frame(mcols(dds_tiss)[candidate_genes_present, c("Chromosome", "Name", "GeneID", "GeneType")])
  rownames(anno_cols) <- candidate_genes_present
  res_X <- cbind(res_X, anno_cols[rownames(res_X), ])
  res_Y <- cbind(res_Y, anno_cols[rownames(res_Y), ])
  
  list(dds = dds_tiss,
       res_X = res_X, res_Y = res_Y,
       X_DEGs = X_DEGs, Y_DEGs = Y_DEGs,
       SCE_candidate_genes = candidate_genes_present,
       design_used = deparse(design(dds_tiss)))
})

names(XY_dosage_sbSCE_by_tissue) <- tissues
XY_dosage_sbSCE_by_tissue <- XY_dosage_sbSCE_by_tissue[!sapply(XY_dosage_sbSCE_by_tissue, is.null)]

saveRDS(XY_dosage_sbSCE_by_tissue, file.path(base, "R_markdown/XY_dosage_sbSCE_by_tissue.RDS"))

# 5. GHE v SCE on sb-genes (ES comparisons)####

library(dplyr)
library(purrr)
library(tibble)

sex_effect_by_tissue        <- readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/sex_effect_by_tissue.RDS")
GHE_SCE_sbgenes_by_tissue   <- readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/GHE_SCE_sbgenes_by_tissue.RDS")

es_matrix_by_tissue <- map(names(GHE_SCE_sbgenes_by_tissue), function(tiss) {
  
  sb_res  <- sex_effect_by_tissue[[tiss]]$res_wt
  ghe_sce <- GHE_SCE_sbgenes_by_tissue[[tiss]]
  sb_genes <- ghe_sce$sb_genes_queried
  
  df <- tibble(
    gene    = sb_genes,
    SB_lfc  = sb_res[sb_genes, "log2FoldChange"],
    GHE_lfc = ghe_sce$res_GHE[sb_genes, "log2FoldChange"],
    SCE_lfc = ghe_sce$res_SCE[sb_genes, "log2FoldChange"],
    Chromosome = ghe_sce$res_GHE[sb_genes, "Chromosome"],
    Name       = ghe_sce$res_GHE[sb_genes, "Name"]
  )
  
  df
})
names(es_matrix_by_tissue) <- names(GHE_SCE_sbgenes_by_tissue)

saveRDS(es_matrix_by_tissue, "/pvol/Manuscript-basis_across_tissues/R_markdown/es_matrix_by_tissue.RDS")

es_matrix_by_tissue <- readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/es_matrix_by_tissue.RDS")

es_panels <- lapply(names(es_matrix_by_tissue), function(tiss) {
  df <- es_matrix_by_tissue[[tiss]]
  
  mat <- as.matrix(df[, c("SB_lfc", "GHE_lfc", "SCE_lfc")])
  rownames(mat) <- df$gene
  
  # Order genes by sex effect: most male-biased (positive, green) on the left,
  # most female-biased (negative, orange) on the right, matching panel A
  gene_order <- rownames(mat)[order(mat[, "SB_lfc"], decreasing = TRUE)]
  
  mat_ordered <- t(mat[gene_order, , drop = FALSE])
  rownames(mat_ordered) <- c("Sex effect", "GHE", "SCE")
  
  # Per-gene: is this gene's sign/magnitude better explained by GHE or SCE?
  # "Correlated" defined as same direction AND |effect| >= half the sex effect's magnitude —
  # adjust this rule if you'd rather use a stricter/looser definition
  same_dir_GHE <- sign(df$SB_lfc) == sign(df$GHE_lfc)
  same_dir_SCE <- sign(df$SB_lfc) == sign(df$SCE_lfc)
  
  pct_GHE <- 100 * mean(same_dir_GHE, na.rm = TRUE)
  pct_SCE <- 100 * mean(same_dir_SCE, na.rm = TRUE)
  
  # Also report the correlation coefficient itself (continuous, threshold-free — your preferred framing)
  cor_GHE <- cor(df$SB_lfc, df$GHE_lfc, use = "complete.obs")
  cor_SCE <- cor(df$SB_lfc, df$SCE_lfc, use = "complete.obs")
  
  list(
    mat = mat_ordered,
    n_genes = nrow(df),
    pct_GHE_concordant = pct_GHE,
    pct_SCE_concordant = pct_SCE,
    cor_GHE = cor_GHE,
    cor_SCE = cor_SCE
  )
})
names(es_panels) <- names(es_matrix_by_tissue)

saveRDS(es_panels, "/pvol/Manuscript-basis_across_tissues/R_markdown/es_panels_by_tissue.RDS")

# Quick look at the summary stats across tissues
summary_df <- map_dfr(names(es_panels), function(t) {
  x <- es_panels[[t]]
  tibble(tissue = t, n_genes = x$n_genes,
         pct_GHE = x$pct_GHE_concordant, pct_SCE = x$pct_SCE_concordant,
         cor_GHE = x$cor_GHE, cor_SCE = x$cor_SCE)
})
summary_df

# 6.  Chromosomal distribution of GHE and SCE sb-genes genes ####
library(DESeq2)
library(dplyr)
library(tibble)
library(purrr)

GHE_SCE_sbgenes_by_tissue <- readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/GHE_SCE_sbgenes_by_tissue.RDS")

chr_class_counts <- map_dfr(names(GHE_SCE_sbgenes_by_tissue), function(tiss) {
  res <- GHE_SCE_sbgenes_by_tissue[[tiss]]
  
  # Hormone effect (GHE) DEGs, classified by chromosome location
  ghe_df <- as.data.frame(res$res_GHE) %>%
    rownames_to_column("gene") %>%
    filter(gene %in% res$GHE_DEGs) %>%
    mutate(
      location = case_when(
        Chromosome == "X" ~ "DEG on X",
        Chromosome == "Y" ~ "DEG on Y",
        TRUE              ~ "DEG on autosome"
      ),
      driver = "Hormone effect"
    )
  
  # Sex chromosome effect (SCE) DEGs, same classification
  sce_df <- as.data.frame(res$res_SCE) %>%
    rownames_to_column("gene") %>%
    filter(gene %in% res$SCE_DEGs) %>%
    mutate(
      location = case_when(
        Chromosome == "X" ~ "DEG on X",
        Chromosome == "Y" ~ "DEG on Y",
        TRUE              ~ "DEG on autosome"
      ),
      driver = "Sex chromosome effect"
    )
  
  bind_rows(ghe_df, sce_df) %>%
    mutate(tissue = tiss) %>%
    count(tissue, driver, location, name = "n")
})

saveRDS(chr_class_counts,
        "/pvol/Manuscript-basis_across_tissues/R_markdown/chr_class_counts.RDS")

# 7. Chromosomal distribution of X and Y dosage SCE genes ####
library(dplyr)
library(tibble)
library(purrr)

XY_dosage_sbSCE_by_tissue <- readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/XY_dosage_sbSCE_by_tissue.RDS")

xy_chr_class_counts <- map_dfr(names(XY_dosage_sbSCE_by_tissue), function(tiss) {
  res <- XY_dosage_sbSCE_by_tissue[[tiss]]
  
  # X-effect DEGs, classified by chromosome location
  x_df <- as.data.frame(res$res_X) %>%
    rownames_to_column("gene") %>%
    filter(gene %in% res$X_DEGs) %>%
    mutate(
      location = case_when(
        Chromosome == "X" ~ "DEG on X",
        Chromosome == "Y" ~ "DEG on Y",
        TRUE              ~ "DEG on autosome"
      ),
      driver = "X-effect"
    )
  
  # Y-effect DEGs, same classification
  y_df <- as.data.frame(res$res_Y) %>%
    rownames_to_column("gene") %>%
    filter(gene %in% res$Y_DEGs) %>%
    mutate(
      location = case_when(
        Chromosome == "X" ~ "DEG on X",
        Chromosome == "Y" ~ "DEG on Y",
        TRUE              ~ "DEG on autosome"
      ),
      driver = "Y-effect"
    )
  
  bind_rows(x_df, y_df) %>%
    mutate(tissue = tiss) %>%
    count(tissue, driver, location, name = "n")
})

saveRDS(xy_chr_class_counts,
        "/pvol/Manuscript-basis_across_tissues/R_markdown/xy_chr_class_counts.RDS")

# 9. Interaction of GHE and SCE ####
# XX and XY animals, both gonad types, excluding XYY_batch (same animals and covariate rule as the GHE/SCE model)
library(DESeq2)
library(dplyr)
library(purrr)
library(tibble)

base <- "/pvol/Manuscript-basis_across_tissues"

sex_effect_by_tissue <- readRDS(file.path(base, "R_markdown/sex_effect_by_tissue.RDS"))
dds <- readRDS(file.path(base, "FILES_FINAL/dds_annotated_final.RDS"))

tissues <- names(sex_effect_by_tissue)

interaction_by_tissue <- lapply(tissues, function(tiss) {
  message("\n==== Interaction model (GHE x SCE): ", tiss, " ====")
  
  sb_genes <- sex_effect_by_tissue[[tiss]]$sb_genes
  
  keep_fcg <- colData(dds)$tissue == tiss & colData(dds)$chromosomes %in% c("XX", "XY") &
    colData(dds)$batch != "XYY_batch"
  keep_fcg <- !is.na(keep_fcg) & keep_fcg
  dds_tiss <- dds[, keep_fcg]
  
  colData(dds_tiss)$chromosomes <- droplevels(factor(as.character(colData(dds_tiss)$chromosomes)))
  colData(dds_tiss)$gonads      <- droplevels(factor(as.character(colData(dds_tiss)$gonads)))
  colData(dds_tiss)$generation  <- droplevels(factor(as.character(colData(dds_tiss)$generation)))
  colData(dds_tiss)$batch       <- droplevels(factor(as.character(colData(dds_tiss)$batch)))
  
  n_gonad <- nlevels(colData(dds_tiss)$gonads)
  n_chrom <- nlevels(colData(dds_tiss)$chromosomes)
  n_gen   <- nlevels(colData(dds_tiss)$generation)
  n_batch <- nlevels(colData(dds_tiss)$batch)
  
  if (n_gonad < 2 || n_chrom < 2) {
    message(tiss, " — missing gonad or chromosome variation. Skipping.")
    return(NULL)
  }
  
  group4 <- interaction(colData(dds_tiss)$gonads, colData(dds_tiss)$chromosomes, drop = TRUE)
  smallestGroupSize <- min(table(group4))
  keep_genes <- rowSums(counts(dds_tiss) >= 10) >= smallestGroupSize
  dds_tiss <- dds_tiss[keep_genes, ]
  
  sb_genes_present <- intersect(sb_genes, rownames(dds_tiss))
  message(tiss, " — sb_genes surviving filter: ", length(sb_genes_present), " / ", length(sb_genes))
  
  if (length(sb_genes_present) == 0) {
    message(tiss, " — no sb_genes survived filtering. Skipping.")
    return(NULL)
  }
  
  # Design: generation and batch where they vary, then gonads, chromosomes and their interaction
  covars <- c(if (n_gen > 1) "generation", if (n_batch > 1) "batch")
  design(dds_tiss) <- as.formula(paste("~", paste(c(covars, "gonads", "chromosomes", "gonads:chromosomes"), collapse = " + ")))
  message(tiss, " — final design: ", deparse(design(dds_tiss)))
  
  dds_tiss <- DESeq(dds_tiss)
  
  interaction_coef <- resultsNames(dds_tiss)[grepl("^gonads.*\\.chromosomes", resultsNames(dds_tiss))]
  if (length(interaction_coef) == 0) {
    message(tiss, " — no interaction coefficient available. Skipping.")
    return(NULL)
  }
  message(tiss, " — interaction coefficient: ", interaction_coef)
  
  res_int_all <- results(dds_tiss, name = interaction_coef)
  
  res_int <- as.data.frame(res_int_all[sb_genes_present, ])
  res_int$padj <- p.adjust(res_int$pvalue, method = "BH")
  
  anno_cols <- as.data.frame(mcols(dds_tiss)[sb_genes_present, c("Chromosome", "Name", "GeneID", "GeneType")])
  rownames(anno_cols) <- sb_genes_present
  res_int <- cbind(res_int, anno_cols[rownames(res_int), ])
  
  interaction_DEGs <- rownames(res_int)[which(!is.na(res_int$padj) & res_int$padj < 0.05)]
  
  message(tiss, " — interaction DEGs: ", length(interaction_DEGs), " / ", length(sb_genes_present), " sb_genes tested")
  
  list(dds = dds_tiss, res_interaction = res_int,
       interaction_DEGs = interaction_DEGs,
       sb_genes_tested = sb_genes_present,
       design_used = deparse(design(dds_tiss)))
})

names(interaction_by_tissue) <- tissues
interaction_by_tissue <- interaction_by_tissue[!sapply(interaction_by_tissue, is.null)]

saveRDS(interaction_by_tissue, file.path(base, "R_markdown/interaction_SCE_GHE_by_tissue.RDS"))

# Pick interesting interaction genes to investigate
interaction_gene_details <- purrr::map_dfr(names(interaction_by_tissue), function(tiss) {
  x <- interaction_by_tissue[[tiss]]
  res <- x$res_interaction
  
  res %>%
    tibble::rownames_to_column("gene") %>%
    filter(gene %in% x$interaction_DEGs) %>%
    transmute(tissue = tiss, gene, log2FoldChange, pvalue, padj)
}) %>%
  arrange(padj)

interaction_gene_details

# Quick summary
sapply(interaction_by_tissue, function(x) length(x$interaction_DEGs))

# per tissue is your headline result


# 10. SCE om autosomal, GHE on sex-linked ####
library(dplyr)

# Most significant GHE gene on X or Y, in muscle
ghe_muscle <- GHE_SCE_sbgenes_by_tissue[["muscle"]]$res_GHE
ghe_xy_candidate <- ghe_muscle %>%
  tibble::rownames_to_column("gene") %>%
  filter(Chromosome %in% c("X", "Y")) %>%
  arrange(padj) %>%
  dplyr::slice(1)

ghe_xy_candidate

# Most significant SCE gene on an autosome, in spleen
sce_spleen <- GHE_SCE_sbgenes_by_tissue[["spleen"]]$res_SCE

sce_autosome_candidates <- sce_spleen %>%
  tibble::rownames_to_column("gene") %>%
  filter(!Chromosome %in% c("X", "Y")) %>%
  filter(!grepl("^LOC", gene)) %>%   # exclude unannotated LOC genes
  arrange(padj)

View(sce_autosome_candidates)   # check the top few before picking

sce_autosome_candidate <- sce_autosome_candidates %>% slice(1)
sce_autosome_candidate

#save for RMD
library(DESeq2)
library(limma)
library(tibble)
library(dplyr)

dds <- readRDS("/pvol/Manuscript-basis_across_tissues/FILES_FINAL/dds_annotated_211.RDS")

assign("get_full_genotype_expression", function(dds_full, tiss, gene) {
  keep <- colData(dds_full)$tissue == tiss & colData(dds_full)$chromosomes %in% c("XX", "XY")
  keep <- !is.na(keep) & keep
  dds_tiss <- dds_full[, keep]
  
  colData(dds_tiss)$batch       <- droplevels(factor(as.character(colData(dds_tiss)$batch)))
  colData(dds_tiss)$generation  <- droplevels(factor(as.character(colData(dds_tiss)$generation)))
  colData(dds_tiss)$gonads      <- droplevels(factor(as.character(colData(dds_tiss)$gonads)))
  colData(dds_tiss)$chromosomes <- droplevels(factor(as.character(colData(dds_tiss)$chromosomes)))
  
  vsd <- vst(dds_tiss, blind = TRUE)
  if (!gene %in% rownames(vsd)) return(NULL)
  
  expr_mat <- assay(vsd)[gene, , drop = FALSE]
  
  n_batch <- nlevels(colData(dds_tiss)$batch)
  n_gen   <- nlevels(colData(dds_tiss)$generation)
  
  if (n_batch > 1 && n_gen > 1) {
    adjusted <- removeBatchEffect(expr_mat, batch = colData(dds_tiss)$batch,
                                  batch2 = colData(dds_tiss)$generation)
  } else if (n_batch > 1) {
    adjusted <- removeBatchEffect(expr_mat, batch = colData(dds_tiss)$batch)
  } else if (n_gen > 1) {
    adjusted <- removeBatchEffect(expr_mat, batch = colData(dds_tiss)$generation)
  } else {
    adjusted <- expr_mat
  }
  
  tibble(
    sample      = colnames(dds_tiss),
    gonads      = colData(dds_tiss)$gonads,
    chromosomes = colData(dds_tiss)$chromosomes,
    expression  = as.numeric(adjusted[1, ])
  )
})

ghe_gene_expr <- get_full_genotype_expression(dds, "muscle", "Araf")
sce_gene_expr <- get_full_genotype_expression(dds, "spleen", "Fer1l6")

saveRDS(list(ghe_gene = "Araf", ghe_tissue = "muscle", ghe_expr = ghe_gene_expr,
             sce_gene = "Fer1l6", sce_tissue = "spleen", sce_expr = sce_gene_expr),
        "/pvol/Manuscript-basis_across_tissues/R_markdown/ghe_sce_example_gene_expr.RDS")

#quick boxplots adjusting for gen and batch
assign("quick_sce_boxplot_adjusted", function(gene, tiss = "spleen") {
  keep <- colData(dds)$tissue == tiss & colData(dds)$chromosomes %in% c("XX", "XY")
  keep <- !is.na(keep) & keep
  dds_tiss <- dds[, keep]
  
  colData(dds_tiss)$gonads      <- droplevels(factor(as.character(colData(dds_tiss)$gonads)))
  colData(dds_tiss)$chromosomes <- droplevels(factor(as.character(colData(dds_tiss)$chromosomes)))
  colData(dds_tiss)$batch       <- droplevels(factor(as.character(colData(dds_tiss)$batch)))
  colData(dds_tiss)$generation  <- droplevels(factor(as.character(colData(dds_tiss)$generation)))
  
  if (!gene %in% rownames(dds_tiss)) {
    message("Gene not found in ", tiss, ": ", gene)
    return(invisible(NULL))
  }
  
  n_batch <- nlevels(colData(dds_tiss)$batch)
  n_gen   <- nlevels(colData(dds_tiss)$generation)
  
  terms <- c("gonads", "chromosomes")
  if (n_gen > 1)   terms <- c(terms, "generation")
  if (n_batch > 1) terms <- c(terms, "batch")
  
  design(dds_tiss) <- as.formula(paste("~", paste(terms, collapse = " + ")))
  dds_tiss <- estimateSizeFactors(dds_tiss)
  dds_tiss <- estimateDispersions(dds_tiss)
  
  norm_counts <- counts(dds_tiss, normalized = TRUE)[gene, ]
  log_counts <- log2(norm_counts + 1)
  
  # Fit a plain linear model on log-counts with the SAME covariates,
  # excluding gonads/chromosomes (the biology we want to KEEP), and take residuals
  # only with respect to the technical terms (generation/batch)
  covariate_df <- as.data.frame(colData(dds_tiss))
  
  technical_terms <- intersect(c("generation", "batch"), terms)
  
  if (length(technical_terms) > 0) {
    technical_formula <- as.formula(paste("log_counts ~", paste(technical_terms, collapse = " + ")))
    fit <- lm(technical_formula, data = covariate_df)
    # residual + overall mean, so values stay on a real, interpretable log2(count+1) scale
    adjusted_log_counts <- residuals(fit) + mean(log_counts)
  } else {
    adjusted_log_counts <- log_counts   # nothing technical to adjust for
  }
  
  df <- tibble(
    chromosomes = colData(dds_tiss)$chromosomes,
    gonads      = colData(dds_tiss)$gonads,
    expression  = adjusted_log_counts
  )
  
  ggplot(df, aes(x = chromosomes, y = expression, fill = gonads)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.8) +
    geom_jitter(width = 0.15, size = 1.5) +
    facet_wrap(~ gonads) +
    scale_fill_manual(values = c("O" = "#993C1D", "T" = "#27500A")) +
    labs(title = paste0(gene, " — ", tiss), y = "log2(normalized count + 1), adjusted")
})

quick_sce_boxplot_adjusted("Bpi")


#quick without adjusting for gen and batch
assign("quick_sce_boxplot", function(gene, tiss = "spleen") {
  keep <- colData(dds)$tissue == tiss & colData(dds)$chromosomes %in% c("XX", "XY")
  keep <- !is.na(keep) & keep
  dds_tiss <- dds[, keep]
  
  vsd <- vst(dds_tiss, blind = TRUE)
  
  if (!gene %in% rownames(vsd)) {
    message("Gene not found in ", tiss, ": ", gene)
    return(invisible(NULL))
  }
  
  df <- tibble(
    chromosomes = colData(dds_tiss)$chromosomes,
    gonads      = colData(dds_tiss)$gonads,
    expression  = assay(vsd)[gene, ]
  )
  
  ggplot(df, aes(x = chromosomes, y = expression, fill = gonads)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.8) +
    geom_jitter(width = 0.15, size = 1.5) +
    facet_wrap(~ gonads) +
    scale_fill_manual(values = c("O" = "#993C1D", "T" = "#27500A")) +
    labs(title = paste0(gene, " — ", tiss))
})

quick_sce_boxplot("Bpi")

#table of genes to help identify interesting ones to explore
library(dplyr)
library(purrr)
library(tibble)

GHE_SCE_sbgenes_by_tissue <- readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/GHE_SCE_sbgenes_by_tissue.RDS")

# SCE effect on AUTOSOMAL genes (sex chromosomes -> autosomal expression)
sce_autosomal_table <- purrr::map_dfr(names(GHE_SCE_sbgenes_by_tissue), function(tiss) {
  x <- GHE_SCE_sbgenes_by_tissue[[tiss]]
  
  x$res_SCE %>%
    tibble::rownames_to_column("gene") %>%
    filter(gene %in% x$SCE_DEGs, !Chromosome %in% c("X", "Y")) %>%
    transmute(effect = "SCE on autosomal gene", tissue = tiss, gene, 
              gene_chromosome = Chromosome, log2FoldChange, pvalue, padj)
})

#GHE effect on SEX-CHROMOSOME genes (hormones -> sex chromosome gene expression)
ghe_sexchrom_table <- purrr::map_dfr(names(GHE_SCE_sbgenes_by_tissue), function(tiss) {
  x <- GHE_SCE_sbgenes_by_tissue[[tiss]]
  
  x$res_GHE %>%
    tibble::rownames_to_column("gene") %>%
    filter(gene %in% x$GHE_DEGs, Chromosome %in% c("X", "Y")) %>%
    transmute(effect = "GHE on sex-chromosome gene", tissue = tiss, gene, 
              gene_chromosome = Chromosome, log2FoldChange, pvalue, padj)
})

combined_table <- bind_rows(sce_autosomal_table, ghe_sexchrom_table) %>%
  arrange(padj)

write.xlsx(combined_table, "/pvol/Manuscript-basis_across_tissues/results/SUPP_SCE_autosomal_GHE_sexchrom_table.xlsx")

#11. HR and epi modifiers correlated with GHE and SCE DEGs ####
# Within-genotype association of candidate regulators with sex-driven genes, without assuming a direction (VST version)
# Epigenetic modifiers vs autosomal X / Y dosage genes (X/Y dosage model); hormone receptors vs GHE genes (GHE/SCE model)
# Expression = DESeq2 variance-stabilising transformation (vst, blind = FALSE, using each model's dispersions)
# Genotype group and generation/batch removed first; association = squared within-group correlation (r^2), averaged over target genes
# Significance: regulator permuted within genotype x batch groups
library(DESeq2)
library(dplyr)
library(tibble)

base <- "/pvol/Manuscript-basis_across_tissues"
XY_dosage_sbSCE_by_tissue <- readRDS(file.path(base, "R_markdown/XY_dosage_sbSCE_by_tissue.RDS"))
GHE_SCE_sbgenes_by_tissue <- readRDS(file.path(base, "R_markdown/GHE_SCE_sbgenes_by_tissue.RDS"))

n_perm     <- 10000
min_target <- 3
set.seed(1)

x_modifiers <- c("Zfx", "Kdm6a", "Kdm5c")
y_modifiers <- c("Uty", "Kdm5d")
hr_genes    <- c("Esr1", "Esr2", "Pgr", "Ar")

assign("is_autosomal", function(chr) !is.na(chr) & chr != "" & !grepl("\\bX\\b|\\bY\\b|MT|Un", chr))

# Genotype group (chromosomes x gonad) + batch-type factors with > 1 level
assign("covariate_frame", function(dds, batch_vars) {
  cd <- as.data.frame(colData(dds))
  df <- data.frame(group = droplevels(interaction(cd$chromosomes, cd$gonads, drop = TRUE)))
  for (v in batch_vars) if (v %in% names(cd) && length(unique(cd[[v]])) > 1) df[[v]] <- droplevels(factor(cd[[v]]))
  df
})

# Shuffle a vector within strata
assign("permute_within", function(x, strata) {
  out <- x
  for (idx in split(seq_along(x), strata)) if (length(idx) > 1) out[idx] <- x[idx][sample.int(length(idx))]
  out
})

# VST expression for all genes in a fitted model (genes x samples)
assign("vst_expr", function(dds) assay(vst(dds, blind = FALSE)))

# Within-genotype association of one regulator with its target genes; E = VST expression matrix for that model
assign("association_test", function(dds, E, regulator, targets, batch_vars, tissue, class) {
  targets <- setdiff(intersect(targets, rownames(E)), regulator)
  if (!regulator %in% rownames(E) || length(targets) < min_target) return(NULL)
  
  covs   <- covariate_frame(dds, batch_vars)
  Q      <- qr(model.matrix(~ ., data = covs))
  strata <- interaction(covs, drop = TRUE)
  df_res <- ncol(dds) - Q$rank - 1
  
  # Residuals after removing genotype group and batch (deviation from own group mean)
  rT <- qr.resid(Q, t(E[targets, , drop = FALSE]))            # samples x target genes
  keep <- apply(rT, 2, sd) > 0
  rT <- rT[, keep, drop = FALSE]
  targets <- targets[keep]
  R  <- as.numeric(E[regulator, ])
  rR <- qr.resid(Q, R)
  if (sd(rR) == 0 || length(targets) < min_target) return(NULL)
  
  r_obs <- as.numeric(stats::cor(rT, rR))
  T_obs <- mean(r_obs^2)
  
  # Null: regulator shuffled within genotype x batch groups, then residualised again
  T_null <- replicate(n_perm, {
    rRp <- qr.resid(Q, permute_within(R, strata))
    mean(as.numeric(stats::cor(rT, rRp))^2)
  })
  
  t_val <- r_obs * sqrt(df_res / (1 - r_obs^2))
  p_g   <- 2 * pt(-abs(t_val), df_res)
  
  summary <- tibble(
    tissue = tissue, class = class, regulator = regulator,
    n_samples = ncol(dds), n_targets = length(targets),
    mean_r2 = T_obs, mean_r2_null = mean(T_null),
    p = (sum(T_null >= T_obs) + 1) / (n_perm + 1)
  )
  genes <- tibble(tissue = tissue, class = class, regulator = regulator, gene = targets,
                  within_group_r = r_obs, p = p_g, padj = p.adjust(p_g, method = "BH")) %>%
    arrange(p)
  null <- tibble(tissue = tissue, class = class, regulator = regulator, T_null = T_null)
  list(summary = summary, genes = genes, null = null)
})

results_list <- list()

# Epigenetic modifiers vs autosomal X / Y dosage genes (X/Y dosage model, all genotypes)
for (tiss in names(XY_dosage_sbSCE_by_tissue)) {
  x   <- XY_dosage_sbSCE_by_tissue[[tiss]]
  dds <- x$dds
  E   <- vst_expr(dds)
  x_targets <- x$X_DEGs[is_autosomal(x$res_X[x$X_DEGs, "Chromosome"])]
  y_targets <- x$Y_DEGs[is_autosomal(x$res_Y[x$Y_DEGs, "Chromosome"])]
  message(tiss, ": ", length(x_targets), " autosomal X dosage genes, ", length(y_targets), " autosomal Y dosage genes")
  
  for (reg in x_modifiers) {
    res_i <- association_test(dds, E, reg, x_targets, "gen_batch", tiss, "X modifier vs autosomal X dosage genes")
    if (!is.null(res_i)) results_list[[length(results_list) + 1]] <- res_i
  }
  for (reg in y_modifiers) {
    res_i <- association_test(dds, E, reg, y_targets, "gen_batch", tiss, "Y modifier vs autosomal Y dosage genes")
    if (!is.null(res_i)) results_list[[length(results_list) + 1]] <- res_i
  }
}

# Hormone receptors vs GHE genes (GHE/SCE model, XX and XY animals)
for (tiss in names(GHE_SCE_sbgenes_by_tissue)) {
  x   <- GHE_SCE_sbgenes_by_tissue[[tiss]]
  dds <- x$dds
  E   <- vst_expr(dds)
  message(tiss, ": ", length(x$GHE_DEGs), " GHE genes")
  
  for (reg in hr_genes) {
    res_i <- association_test(dds, E, reg, x$GHE_DEGs, c("generation", "batch"), tiss, "Hormone receptor vs GHE genes")
    if (!is.null(res_i)) results_list[[length(results_list) + 1]] <- res_i
  }
}

# Combine; BH across all regulator x tissue tests
assoc_summary_vst <- bind_rows(lapply(results_list, `[[`, "summary")) %>%
  mutate(padj = p.adjust(p, method = "BH"))
assoc_genes_vst <- bind_rows(lapply(results_list, `[[`, "genes"))
assoc_null_vst  <- bind_rows(lapply(results_list, `[[`, "null"))

print(assoc_summary_vst %>% dplyr::select(tissue, regulator, n_targets, mean_r2, mean_r2_null, p, padj),
      n = Inf, width = Inf)

saveRDS(list(summary = assoc_summary_vst, genes = assoc_genes_vst, null = assoc_null_vst,
             settings = list(n_perm = n_perm, min_target = min_target)),
        file.path(base, "R_markdown/regulator_within_genotype_association_nondirectional_vst.RDS"))

# Check that the null distributions were saved
names(readRDS(file.path(base, "R_markdown/regulator_within_genotype_association_nondirectional_vst.RDS")))

# 12. Pathway enrichment (GHE and SCE genes) ####
library(ReactomePA)
library(clusterProfiler)
library(dplyr)
library(purrr)
library(tibble)

GHE_SCE_sbgenes_by_tissue <- readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/GHE_SCE_sbgenes_by_tissue.RDS")
sex_effect_by_tissue <- readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/sex_effect_by_tissue.RDS")

annotation <- read.delim(
  "/pvol/Manuscript-basis_across_tissues/RN_8_anno.tsv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Confirm the Gene ID column actually looks like NCBI Entrez IDs (numeric) before trusting it
head(annotation$`Gene ID`)
is_numeric_id <- all(grepl("^[0-9]+$", na.omit(annotation$`Gene ID`)[1:20]))
message("Gene ID column looks like Entrez/NCBI numeric IDs: ", is_numeric_id)

symbol_to_entrez_map <- annotation %>%
  distinct(Symbol, `Gene ID`) %>%
  filter(!is.na(Symbol), !is.na(`Gene ID`)) %>%
  distinct(Symbol, .keep_all = TRUE)   # one Entrez ID per symbol, in case of duplicates

assign("symbol_to_entrez", function(symbols) {
  ids <- symbol_to_entrez_map$`Gene ID`[match(symbols, symbol_to_entrez_map$Symbol)]
  names(ids) <- symbols
  ids
})

# reverse lookup from our own annotation (replaces readable = TRUE / org.Rn.eg.db)
entrez_to_symbol_map <- symbol_to_entrez_map %>%
  distinct(`Gene ID`, Symbol) %>%
  distinct(`Gene ID`, .keep_all = TRUE)

assign("entrez_ids_to_symbols", function(id_string) {
  ids <- strsplit(id_string, "/")[[1]]
  sym <- entrez_to_symbol_map$Symbol[match(ids, entrez_to_symbol_map$`Gene ID`)]
  sym[is.na(sym)] <- ids[is.na(sym)]   # keep the Entrez ID if a gene isn't in our annotation
  paste(sym, collapse = "/")
})

assign("run_reactome", function(gene_symbols, universe_symbols, label) {
  if (length(gene_symbols) < 3) return(NULL)
  
  gene_entrez     <- na.omit(symbol_to_entrez(gene_symbols))
  universe_entrez <- na.omit(symbol_to_entrez(universe_symbols))
  
  if (length(gene_entrez) < 3) return(NULL)
  
  res <- tryCatch(
    enrichPathway(gene = as.character(gene_entrez),
                  universe = as.character(universe_entrez),
                  organism = "rat", pvalueCutoff = 0.05, qvalueCutoff = 0.2,
                  readable = FALSE),
    error = function(e) NULL
  )
  
  if (is.null(res) || nrow(res@result) == 0) return(NULL)
  
  res@result %>%
    mutate(geneID = vapply(geneID, entrez_ids_to_symbols, character(1), USE.NAMES = FALSE),
           effect = label)
})

tissues <- names(GHE_SCE_sbgenes_by_tissue)

reactome_results <- map_dfr(tissues, function(tiss) {
  ghe_sce  <- GHE_SCE_sbgenes_by_tissue[[tiss]]
  universe <- rownames(sex_effect_by_tissue[[tiss]]$res_wt)   # all genes tested in the WT sex comparison
  
  bind_rows(run_reactome(ghe_sce$GHE_DEGs, universe, "GHE"),
            run_reactome(ghe_sce$SCE_DEGs, universe, "SCE")) %>%
    mutate(tissue = tiss)
})

saveRDS(reactome_results, "/pvol/Manuscript-basis_across_tissues/R_markdown/reactome_results_all.RDS")

# 12b. Pathway enrichment with sex-biased genes as background (sensitivity check) ####
# Run after section 12 (uses run_reactome and the ID mapping defined there)
library(dplyr)
library(purrr)
library(tidyr)

base <- "/pvol/Manuscript-basis_across_tissues"

reactome_results_sb <- map_dfr(tissues, function(tiss) {
  ghe_sce  <- GHE_SCE_sbgenes_by_tissue[[tiss]]
  universe <- ghe_sce$sb_genes_queried   # only the sex-biased genes the GHE/SCE genes were chosen from
  message(tiss, " — background: ", length(universe), " sex-biased genes | GHE: ", length(ghe_sce$GHE_DEGs),
          " | SCE: ", length(ghe_sce$SCE_DEGs))
  
  bind_rows(run_reactome(ghe_sce$GHE_DEGs, universe, "GHE"),
            run_reactome(ghe_sce$SCE_DEGs, universe, "SCE")) %>%
    mutate(tissue = tiss)
})

saveRDS(reactome_results_sb, file.path(base, "R_markdown/reactome_results_sbBackground.RDS"))

# Compare significant pathways (same filters as the figure: FDR < 0.05, at least 2 genes)
reactome_results_all <- readRDS(file.path(base, "R_markdown/reactome_results_all.RDS"))

assign("sig_of", function(res, suffix) {
  if (nrow(res) == 0) return(tibble(tissue = character(), effect = character(), ID = character(), Description = character()))
  res %>%
    dplyr::filter(p.adjust < 0.05, Count > 1) %>%
    dplyr::select(tissue, effect, ID, Description, padj = p.adjust, genes = Count) %>%
    dplyr::rename_with(~ paste0(.x, "_", suffix), c(padj, genes))
})
pathway_comparison <- full_join(sig_of(reactome_results_all, "all"), sig_of(reactome_results_sb, "sb"),
                                by = c("tissue", "effect", "ID", "Description")) %>%
  mutate(found_in = case_when(!is.na(padj_all) & !is.na(padj_sb) ~ "both",
                              !is.na(padj_all)                    ~ "all-genes background only",
                              TRUE                                ~ "sex-biased background only")) %>%
  arrange(tissue, effect, found_in, padj_all)

# Summary: number of significant pathways per tissue and effect, by which background found them
pathway_comparison %>%
  dplyr::count(tissue, effect, found_in) %>%
  pivot_wider(names_from = found_in, values_from = n, values_fill = 0)

# Pathways significant with both backgrounds: driven by hormones / chromosomes specifically, not just sex-biased
pathway_comparison %>% dplyr::filter(found_in == "both") %>% print(n = Inf, width = Inf)

saveRDS(pathway_comparison, file.path(base, "R_markdown/reactome_background_comparison.RDS"))

# 13. XCI escape across tissues (all genes) ####
library(DESeq2)
library(dplyr)
library(purrr)
library(tibble)

XY_dosage_sbSCE_by_tissue <- readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/XY_dosage_sbSCE_by_tissue.RDS")

# --- Step 1: X-chromosome-wide dosage results per tissue ---
x_escape_results <- map(names(XY_dosage_sbSCE_by_tissue), function(tiss) {
  dds_tiss <- XY_dosage_sbSCE_by_tissue[[tiss]]$dds
  
  res_X_full <- results(dds_tiss, name = "numbX")
  res_df <- as.data.frame(res_X_full) %>% tibble::rownames_to_column("gene")
  
  anno_cols <- as.data.frame(mcols(dds_tiss)[, c("Chromosome", "Name", "GeneID", "GeneType")])
  anno_cols$gene <- rownames(mcols(dds_tiss))
  res_df <- left_join(res_df, anno_cols, by = "gene")
  
  # restrict to X-linked genes, re-adjust BH within that subset only
  res_X_chr <- res_df %>% filter(Chromosome == "X")
  res_X_chr$padj_X <- p.adjust(res_X_chr$pvalue, method = "BH")
  res_X_chr$tissue <- tiss
  res_X_chr$n_X_genes_tested <- nrow(res_X_chr)
  
  res_X_chr
})
names(x_escape_results) <- names(XY_dosage_sbSCE_by_tissue)
x_escape_all <- bind_rows(x_escape_results)

saveRDS(x_escape_all, "/pvol/Manuscript-basis_across_tissues/R_markdown/x_escape_all_tissues.RDS")

# --- Step 2: classify escapees ---
# escape = FDR < 0.05 AND >10% higher expression per additional X (2X vs 1X)
escape_lfc_threshold <- log2(1.10)

escapees_by_tissue <- x_escape_all %>%
  filter(!is.na(padj_X), padj_X < 0.05, log2FoldChange > escape_lfc_threshold) %>%
  group_by(tissue) %>%
  summarise(genes = list(gene), .groups = "drop")

escapee_list <- setNames(escapees_by_tissue$genes, escapees_by_tissue$tissue)

saveRDS(escapee_list, "/pvol/Manuscript-basis_across_tissues/R_markdown/xci_escapee_list_by_tissue.RDS")

# 14. JASPAR TF motif enrichment ####
library(GenomicFeatures)
library(Biostrings)
library(rtracklayer)
library(dplyr)
library(purrr)
library(tibble)
library(txdbmaker)
#skip below until step 5 when redoing analysis
#If creating from scratch, if not skip steps 1-4, start below by loading
# STEP 1: Build TxDb from your GTF, load matching genome FASTA

gtf_path    <- "/pvol/Manuscript-basis_across_tissues/GCF_036323735.1_GRCr8_genomic.gtf.gz"
fasta_path  <- "/pvol/Manuscript-basis_across_tissues/GCF_036323735.1_GRCr8_genomic.fna.gz"

txdb <- makeTxDbFromGFF(gtf_path, format = "gtf")

# genome FASTA — Rsamtools needs an uncompressed, indexed FASTA
# if your .fna.gz isn't already bgzipped+indexed, decompress/reindex once:
fasta_unzipped <- sub("\\.gz$", "", fasta_path)
if (!file.exists(fasta_unzipped)) {
  R.utils::gunzip(fasta_path, destname = fasta_unzipped, remove = FALSE)
}
if (!file.exists(paste0(fasta_unzipped, ".fai"))) {
  Rsamtools::indexFa(fasta_unzipped)
}
genome_seq <- Rsamtools::FaFile(fasta_unzipped)

# --- sanity check: do seqnames match between TxDb and FASTA? ---
txdb_seqnames   <- seqlevels(txdb)
fasta_seqnames  <- seqnames(seqinfo(genome_seq))
message("TxDb seqnames (first 5): ", paste(head(txdb_seqnames, 5), collapse = ", "))
message("FASTA seqnames (first 5): ", paste(head(fasta_seqnames, 5), collapse = ", "))
message("Seqnames match: ", all(txdb_seqnames %in% fasta_seqnames))
# STOP AND CHECK THIS MESSAGE before proceeding 

# STEP 2: Get gene symbol -> TSS mapping

# Map gene_id (from GTF) to gene symbol, since your annotation/DEG lists
# use gene symbols (e.g. "Kdm6a"), not the GTF's internal gene_id
gtf_gr <- import(gtf_path, format = "gtf")
gene_symbol_map <- as.data.frame(gtf_gr) %>%
  dplyr::filter(type == "gene") %>%
  dplyr::select(gene_id, gene_symbol = gene) %>%   # "gene" column holds the symbol in this RefSeq GTF
  distinct()

genes_gr <- genes(txdb)  # one range per gene_id, TSS-aware via strand

genes_df <- as.data.frame(genes_gr) %>%
  dplyr::rename(gene_symbol = gene_id)

message("Total genes: ", nrow(genes_df))
print(head(genes_df$gene_symbol))

# STEP 3: Build -1000/+100bp promoter windows around TSS

assign("get_promoter_windows", function(genes_df, upstream = 1000, downstream = 100) {
  genes_df %>%
    mutate(
      tss = ifelse(strand == "+", start, end),
      prom_start = ifelse(strand == "+", tss - upstream, tss - downstream),
      prom_end   = ifelse(strand == "+", tss + downstream, tss + upstream)
    ) %>%
    filter(prom_start > 0)
})

promoter_df <- get_promoter_windows(genes_df)

promoter_gr <- GRanges(
  seqnames = promoter_df$seqnames,
  ranges   = IRanges(start = promoter_df$prom_start, end = promoter_df$prom_end),
  strand   = promoter_df$strand,
  gene_symbol = promoter_df$gene_symbol
)

# STEP 4: Extract promoter sequences

seqlevels(promoter_gr) <- seqlevels(genome_seq)
seqlengths(promoter_gr) <- seqlengths(genome_seq)

promoter_gr_trimmed <- trim(promoter_gr)

n_trimmed <- sum(width(promoter_gr_trimmed) != width(promoter_gr))
message(n_trimmed, " promoter windows were clipped for running past a contig boundary")

promoter_seqs <- getSeq(genome_seq, promoter_gr_trimmed)
names(promoter_seqs) <- promoter_gr_trimmed$gene_symbol

saveRDS(promoter_seqs, "/pvol/Manuscript-basis_across_tissues/R_markdown/promoter_seqs_all_genes.RDS")

message("Total promoter sequences extracted: ", length(promoter_seqs))

## START HERE to load saved files ####
library(TFBSTools)
library(motifmatchr)
library(Biostrings)
library(dplyr)
library(purrr)
library(tibble)

# STEP 5: Load JASPAR CORE vertebrate motifs (from local file, JASPAR2026 release)
jaspar_file <- "/pvol/Manuscript-basis_across_tissues/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt"
sq <- readJASPARMatrix(jaspar_file, matrixClass = "PFM")

message("Total JASPAR motifs retrieved: ", length(sq))

# reload the other objects needed downstream
promoter_seqs <- readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/promoter_seqs_all_genes.RDS")
GHE_SCE_sbgenes_by_tissue <- readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/GHE_SCE_sbgenes_by_tissue.RDS")

message("Promoter sequences loaded: ", length(promoter_seqs))


# STEP 6: Scan all extracted promoter sequences for motif matches

# motif_matches <- matchMotifs(sq, promoter_seqs, out = "matches")
# 
# match_mat <- motifMatches(motif_matches)
# rownames(match_mat) <- names(promoter_seqs)
# colnames(match_mat) <- name(sq)
# 
# saveRDS(match_mat, "/pvol/Manuscript-basis_across_tissues/R_markdown/jaspar_motif_match_matrix.RDS")
# 
# message("Motif match matrix: ", nrow(match_mat), " genes x ", ncol(match_mat), " motifs")

# STEP 6: motif matches (unchanged since promoters and motifs haven't changed) — load the saved matrix
match_mat <- readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/jaspar_motif_match_matrix.RDS")
message("Motif match matrix: ", nrow(match_mat), " genes x ", ncol(match_mat), " motifs")

# STEP 7: Per-tissue Fisher's exact enrichment tests, SCE and GHE separately

assign("run_motif_enrichment", function(foreground_genes, background_genes, match_mat) {
  foreground_genes <- intersect(foreground_genes, rownames(match_mat))
  background_genes <- intersect(background_genes, rownames(match_mat))
  bg_only <- setdiff(background_genes, foreground_genes)
  
  if (length(foreground_genes) < 3 || length(bg_only) < 3) return(NULL)
  
  map_dfr(colnames(match_mat), function(motif) {
    fg_with    <- sum(match_mat[foreground_genes, motif])
    fg_without <- length(foreground_genes) - fg_with
    bg_with    <- sum(match_mat[bg_only, motif])
    bg_without <- length(bg_only) - bg_with
    
    ft <- fisher.test(matrix(c(fg_with, fg_without, bg_with, bg_without), nrow = 2))
    
    tibble(
      motif = motif,
      n_foreground = length(foreground_genes),
      n_background = length(bg_only),
      fg_with_motif = fg_with,
      bg_with_motif = bg_with,
      odds_ratio = unname(ft$estimate),
      pvalue = ft$p.value
    )
  })
})

tissues <- names(GHE_SCE_sbgenes_by_tissue)

# --- SCE enrichment, per tissue: background = full filtered dds gene list ---
sce_enrichment_by_tissue <- map(tissues, function(tiss) {
  x <- GHE_SCE_sbgenes_by_tissue[[tiss]]
  background_genes <- rownames(x$dds)   # ALL genes tested in this tissue's model, not just sb_genes
  
  res <- run_motif_enrichment(x$SCE_DEGs, background_genes, match_mat)
  if (is.null(res)) return(NULL)
  
  res$padj <- p.adjust(res$pvalue, method = "BH")
  res$tissue <- tiss
  res
})
names(sce_enrichment_by_tissue) <- tissues
sce_enrichment_all <- bind_rows(sce_enrichment_by_tissue)

# --- GHE enrichment, per tissue: same fix ---
ghe_enrichment_by_tissue <- map(tissues, function(tiss) {
  x <- GHE_SCE_sbgenes_by_tissue[[tiss]]
  background_genes <- rownames(x$dds)
  
  res <- run_motif_enrichment(x$GHE_DEGs, background_genes, match_mat)
  if (is.null(res)) return(NULL)
  
  res$padj <- p.adjust(res$pvalue, method = "BH")
  res$tissue <- tiss
  res
})
names(ghe_enrichment_by_tissue) <- tissues
ghe_enrichment_all <- bind_rows(ghe_enrichment_by_tissue)

saveRDS(list(sce_enrichment = sce_enrichment_all, ghe_enrichment = ghe_enrichment_all),
        "/pvol/Manuscript-basis_across_tissues/R_markdown/jaspar_enrichment_results.RDS")

sce_enrichment_all %>% filter(padj < 0.05) %>% arrange(padj) %>% head(20)
ghe_enrichment_all %>% filter(padj < 0.05) %>% arrange(padj) %>% head(20)

sce_sig <- sce_enrichment_all %>% filter(padj < 0.05)
ghe_sig <- ghe_enrichment_all %>% filter(padj < 0.05)

message("SCE: ", n_distinct(sce_sig$motif), " unique significant motifs, across tissues: ",
        paste(unique(sce_sig$tissue), collapse = ", "))
message("GHE: ", n_distinct(ghe_sig$motif), " unique significant motifs, across tissues: ",
        paste(unique(ghe_sig$tissue), collapse = ", "))

#group into TF families
library(httr)
library(jsonlite)
library(purrr)
library(dplyr)
library(tibble)

assign("get_jaspar_family", function(matrix_id) {
  url <- paste0("https://jaspar.elixir.no/api/v1/matrix/", matrix_id, "/")
  
  result <- tryCatch({
    resp <- GET(url, timeout(10))
    if (status_code(resp) != 200) return(NA_character_)
    content_data <- fromJSON(content(resp, as = "text", encoding = "UTF-8"))
    paste(content_data$family, collapse = "; ")
  }, error = function(e) NA_character_)
  
  result
})

matrix_ids <- ID(sq)   # e.g. "MA0002.1"

# query once per unique ID, with a small progress indicator since 1019 calls takes a while
family_lookup <- map_chr(seq_along(matrix_ids), function(i) {
  if (i %% 50 == 0) message("Queried ", i, " / ", length(matrix_ids))
  get_jaspar_family(matrix_ids[i])
})

motif_family_raw <- tibble(id = matrix_ids, motif = name(sq), family = family_lookup)

saveRDS(motif_family_raw, "/pvol/Manuscript-basis_across_tissues/R_markdown/jaspar_family_lookup.RDS")

#check for AR and ER targets
library(dplyr)

enrichment_results <- readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/jaspar_enrichment_results.RDS")
ghe_enrichment_all <- enrichment_results$ghe_enrichment

motif_family_raw <- readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/jaspar_family_lookup.RDS")
motif_family_raw %>% filter(grepl("^AR$|^ESR1$|^ESR2$|estrogen|androgen", motif, ignore.case = TRUE))

View(ghe_enrichment_all %>% 
       filter(motif %in% c("AR", "ESR1", "ESR2")) %>% 
       arrange(padj)) #none enriched, report and save all TFBS motif enrichment as SUPP

# 15. Species integration- ortholog maps, build once ####
#build orthologs maps - human/mouse, human/rat are from NCBI which maps to humans as ref, mouse/rat use MGI/Alliance of genome
library(dplyr)
library(readr)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(org.Mm.eg.db)

#retreive genes from my tested genes in all species
base <- "/pvol/Manuscript-basis_across_tissues"
sp   <- file.path(base, "Species_blast")

FCG_MOUSE_lm_stats    <- readRDS(file.path(base, "FCG_mouse_four_tissues_lm_stats.RDS"))
gtex_v11_sex_res_full <- readRDS(file.path(base, "gtex_v11_sex_res_full.RDS"))

assign("find_gene_ids", function(tb) {
  cand <- c("gene", "Gene", "symbol", "Symbol", "SYMBOL", "gene_name", "gene_symbol", "GeneSymbol", "hgnc_symbol")
  hit <- intersect(cand, names(tb))
  if (length(hit)) return(as.character(tb[[hit[1]]]))
  rn <- rownames(tb)
  if (!identical(rn, as.character(seq_len(nrow(tb))))) return(rn)
  stop("No gene column or gene row names. Columns are: ", paste(names(tb), collapse = ", "))
})

mouse_by_tissue <- lapply(names(FCG_MOUSE_lm_stats), function(tiss) {
  nm <- grep("^dds", names(FCG_MOUSE_lm_stats[[tiss]]), value = TRUE)
  if (length(nm) != 1) stop(tiss, ": expected one dds element, found: ", paste(nm, collapse = ", "))
  find_gene_ids(FCG_MOUSE_lm_stats[[tiss]][[nm]][["main_SCE_GHE"]][["SCE"]])
})
names(mouse_by_tissue) <- names(FCG_MOUSE_lm_stats)

human_by_tissue <- lapply(gtex_v11_sex_res_full, find_gene_ids)

sapply(mouse_by_tissue, function(x) length(unique(x)))
sapply(human_by_tissue, function(x) length(unique(x)))

mouse_genes <- unique(unlist(mouse_by_tissue, use.names = FALSE))
human_genes <- unique(unlist(human_by_tissue, use.names = FALSE))
mouse_genes <- mouse_genes[!is.na(mouse_genes) & mouse_genes != ""]
human_genes <- human_genes[!is.na(human_genes) & human_genes != ""]

length(mouse_genes)
length(human_genes)
head(mouse_genes)
head(human_genes)

# Entrez lookup for tested genes
human_entrez <- AnnotationDbi::select(org.Hs.eg.db, keys = unique(human_genes),
                                      keytype = "SYMBOL", columns = "ENTREZID")
mouse_entrez <- AnnotationDbi::select(org.Mm.eg.db, keys = unique(mouse_genes),
                                      keytype = "SYMBOL", columns = "ENTREZID")

sum(!is.na(human_entrez$ENTREZID)) / length(unique(human_genes))
sum(!is.na(mouse_entrez$ENTREZID)) / length(unique(mouse_genes))

# NCBI orthologs: rat-human, mouse-human
if (!file.exists(file.path(sp, "gene_orthologs.gz")))
  download.file("https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_orthologs.gz",
                file.path(sp, "gene_orthologs.gz"), mode = "wb")

orth_raw <- readr::read_tsv(file.path(sp, "gene_orthologs.gz"), show_col_types = FALSE)

orth <- orth_raw %>%
  dplyr::filter(`#tax_id` %in% c(10116, 10090, 9606), Other_tax_id %in% c(10116, 10090, 9606)) %>%
  dplyr::transmute(tax_a = `#tax_id`, gene_a = as.character(GeneID),
                   tax_b = Other_tax_id, gene_b = as.character(Other_GeneID))
rm(orth_raw)

assign("get_pair", function(tax1, tax2) {
  dplyr::bind_rows(
    orth %>% dplyr::filter(tax_a == tax1, tax_b == tax2) %>% dplyr::select(gene_a, gene_b),
    orth %>% dplyr::filter(tax_a == tax2, tax_b == tax1) %>% dplyr::select(gene_a = gene_b, gene_b = gene_a)
  ) %>% dplyr::distinct()
})

rat_human   <- get_pair(10116, 9606) %>% dplyr::rename(rat = gene_a, human = gene_b)
mouse_human <- get_pair(10090, 9606) %>% dplyr::rename(mouse = gene_a, human = gene_b)

annotation <- read.delim(file.path(base, "RN_8_anno.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
rat_sym <- annotation %>%
  dplyr::distinct(`Gene ID`, Symbol) %>%
  dplyr::transmute(id = as.character(`Gene ID`), symbol = Symbol) %>%
  dplyr::distinct(id, .keep_all = TRUE)

assign("sym_hs", function(ids) AnnotationDbi::mapIds(org.Hs.eg.db, keys = unique(ids), keytype = "ENTREZID", column = "SYMBOL", multiVals = "first"))
assign("sym_mm", function(ids) AnnotationDbi::mapIds(org.Mm.eg.db, keys = unique(ids), keytype = "ENTREZID", column = "SYMBOL", multiVals = "first"))

assign("add_symbols", function(df) {
  if ("rat"   %in% names(df)) df$rat_symbol   <- rat_sym$symbol[match(df$rat, rat_sym$id)]
  if ("mouse" %in% names(df)) df$mouse_symbol <- unname(sym_mm(df$mouse)[df$mouse])
  if ("human" %in% names(df)) df$human_symbol <- unname(sym_hs(df$human)[df$human])
  df
})

rat_human   <- add_symbols(rat_human)
mouse_human <- add_symbols(mouse_human)

message("rat-human (NCBI): ",   nrow(rat_human),   " pairs, ", dplyr::n_distinct(rat_human$rat),     " rat genes")
message("mouse-human (NCBI): ", nrow(mouse_human), " pairs, ", dplyr::n_distinct(mouse_human$mouse), " mouse genes")

# MGI direct rat-mouse orthologs
hom <- readr::read_tsv(file.path(sp, "HOM_AllOrganism.rpt"), show_col_types = FALSE)

hom3 <- hom %>%
  dplyr::filter(`NCBI Taxon ID` %in% c(10116, 10090, 9606)) %>%
  dplyr::transmute(class = `DB Class Key`, tax = `NCBI Taxon ID`,
                   entrez = as.character(`EntrezGene ID`), symbol = Symbol) %>%
  dplyr::filter(!is.na(entrez))

rat   <- hom3 %>% dplyr::filter(tax == 10116) %>% dplyr::select(class, rat = entrez, rat_symbol = symbol)
mouse <- hom3 %>% dplyr::filter(tax == 10090) %>% dplyr::select(class, mouse = entrez, mouse_symbol = symbol)
human <- hom3 %>% dplyr::filter(tax == 9606)  %>% dplyr::select(class, human = entrez, human_symbol = symbol)

rat_mouse_direct <- dplyr::inner_join(rat, mouse, by = "class", relationship = "many-to-many")

message("rat-mouse (MGI): ", nrow(rat_mouse_direct), " pairs, ", dplyr::n_distinct(rat_mouse_direct$rat), " rat genes")
mean(unique(rat$rat) %in% as.character(annotation$`Gene ID`))

#Patch rat-human: add MGI rat-human pairs missing from NCBI, plus Xist 
mgi_rat_human <- dplyr::inner_join(
  rat   %>% dplyr::select(class, rat, rat_symbol),
  human %>% dplyr::select(class, human, human_symbol),
  by = "class", relationship = "many-to-many"
) %>% dplyr::select(-class)

# Rat Xist has no human pair in NCBI or MGI; linked via mouse Xist
# (rat 100911498 -> mouse 213742 in NCBI; mouse 213742 -> human 7503 in MGI)
xist_manual <- tibble::tibble(rat = "100911498", human = "7503", rat_symbol = "Xist", human_symbol = "XIST")

mgi_added <- dplyr::anti_join(mgi_rat_human, rat_human, by = c("rat", "human"))
xist_added <- xist_manual %>%
  dplyr::anti_join(rat_human, by = c("rat", "human")) %>%
  dplyr::anti_join(mgi_added, by = c("rat", "human"))

rat_human <- dplyr::bind_rows(
  rat_human  %>% dplyr::mutate(source = "NCBI"),
  mgi_added  %>% dplyr::mutate(source = "MGI"),
  xist_added %>% dplyr::mutate(source = "manual (via mouse Xist)")
)

message("rat-human after MGI patch: ", nrow(rat_human), " pairs (", nrow(mgi_added), " added from MGI, ",
        nrow(xist_added), " added manually)")

# Patch mouse-human: add MGI mouse-human pairs missing from NCBI 
mgi_mouse_human <- dplyr::inner_join(
  mouse %>% dplyr::select(class, mouse, mouse_symbol),
  human %>% dplyr::select(class, human, human_symbol),
  by = "class", relationship = "many-to-many"
) %>% dplyr::select(-class)

mh_added <- dplyr::anti_join(mgi_mouse_human, mouse_human, by = c("mouse", "human"))

mouse_human <- dplyr::bind_rows(
  mouse_human %>% dplyr::mutate(source = "NCBI"),
  mh_added    %>% dplyr::mutate(source = "MGI")
)

message("mouse-human after MGI patch: ", nrow(mouse_human), " pairs (", nrow(mh_added), " added from MGI)")

#Patch rat-mouse: add direct NCBI rat-mouse pairs missing from MGI (incl. Xist, Ube2q2l)
ncbi_rat_mouse <- get_pair(10116, 10090) %>% dplyr::rename(rat = gene_a, mouse = gene_b)
ncbi_rat_mouse$rat_symbol   <- rat_sym$symbol[match(ncbi_rat_mouse$rat, rat_sym$id)]
ncbi_rat_mouse$mouse_symbol <- unname(sym_mm(ncbi_rat_mouse$mouse)[ncbi_rat_mouse$mouse])

rm_added <- dplyr::anti_join(ncbi_rat_mouse, rat_mouse_direct, by = c("rat", "mouse"))

rat_mouse_direct <- dplyr::bind_rows(
  rat_mouse_direct %>% dplyr::mutate(source = "MGI"),
  rm_added         %>% dplyr::mutate(source = "NCBI")
)

message("rat-mouse after NCBI patch: ", nrow(rat_mouse_direct), " pairs (", nrow(rm_added), " added from NCBI)")

#Fill genes with NO partner via the third species (genome-wide)
# Adds x-y only when x has no y partner AND y has no x partner, and x->z->y exists.
bridge_rat_mouse <- TRUE   # rat-mouse via human, only for genes with no rat-mouse partner at all

assign("bridge", function(target, x, y, via_xz, via_zy, z) {
  dplyr::inner_join(
    via_xz %>% dplyr::select(dplyr::all_of(c(x, z))) %>% dplyr::distinct(),
    via_zy %>% dplyr::select(dplyr::all_of(c(z, y))) %>% dplyr::distinct(),
    by = z, relationship = "many-to-many"
  ) %>%
    dplyr::select(dplyr::all_of(c(x, y))) %>%
    dplyr::distinct() %>%
    dplyr::filter(!.data[[x]] %in% target[[x]], !.data[[y]] %in% target[[y]]) %>%
    add_symbols()
})

# Use the pre-fill tables for every bridge so fills don't build on each other
rh0 <- rat_human; mh0 <- mouse_human; rm0 <- rat_mouse_direct

rh_bridge <- bridge(rh0, "rat",   "human", rm0, mh0, "mouse")
mh_bridge <- bridge(mh0, "mouse", "human", rm0, rh0, "rat")
rm_bridge <- if (bridge_rat_mouse) bridge(rm0, "rat", "mouse", rh0, mh0, "human") else rm0[0, c("rat", "mouse")]

rat_human        <- dplyr::bind_rows(rat_human,        rh_bridge %>% dplyr::mutate(source = "inferred via mouse"))
mouse_human      <- dplyr::bind_rows(mouse_human,      mh_bridge %>% dplyr::mutate(source = "inferred via rat"))
rat_mouse_direct <- dplyr::bind_rows(rat_mouse_direct, rm_bridge %>% dplyr::mutate(source = "inferred via human"))

message("Bridged additions: rat-human ", nrow(rh_bridge), " | mouse-human ", nrow(mh_bridge),
        " | rat-mouse ", nrow(rm_bridge))

#Manual X/Y additions (by symbol; IDs looked up, existing pairs skipped) 
manual_rh <- tibble::tribble(
  ~rat_symbol, ~human_symbol,
  "Zfy1",   "ZFY",
  "Tspy1",  "TSPY1",
  "Sry2",   "SRY",
  "Sry3",   "SRY",
  "Sry3B1", "SRY",
  "Sry3C",  "SRY",
  "Sry3b2", "SRY",
  "Sry4",   "SRY"
)

manual_mh <- tibble::tribble(
  ~mouse_symbol, ~human_symbol,
  "Zfy1", "ZFY",
  "Zfy2", "ZFY",
  "Sry",  "SRY"
)

manual_rm <- tibble::tribble(
  ~rat_symbol, ~mouse_symbol,
  "Sry",    "Sry",
  "Sry3A",  "Sry",
  "Sry2",   "Sry",
  "Sry3",   "Sry",
  "Sry3B1", "Sry",
  "Sry3C",  "Sry",
  "Sry3b2", "Sry",
  "Sry4",   "Sry"
)

assign("id_rat", function(s) rat_sym$id[match(s, rat_sym$symbol)])
assign("id_org", function(db, s) {
  ok  <- s %in% AnnotationDbi::keys(db, keytype = "SYMBOL")
  out <- rep(NA_character_, length(s))
  if (any(ok)) out[ok] <- unname(AnnotationDbi::mapIds(db, keys = s[ok], keytype = "SYMBOL",
                                                       column = "ENTREZID", multiVals = "first"))
  out
})

assign("resolve", function(df) {
  if ("rat_symbol"   %in% names(df)) df$rat   <- id_rat(df$rat_symbol)
  if ("mouse_symbol" %in% names(df)) df$mouse <- id_org(org.Mm.eg.db, df$mouse_symbol)
  if ("human_symbol" %in% names(df)) df$human <- id_org(org.Hs.eg.db, df$human_symbol)
  bad <- df[!stats::complete.cases(df), ]
  if (nrow(bad)) { message("Manual rows skipped (symbol not found):"); print(bad) }
  df[stats::complete.cases(df), ]
})

man_rh <- resolve(manual_rh) %>% dplyr::anti_join(rat_human,        by = c("rat", "human"))
man_mh <- resolve(manual_mh) %>% dplyr::anti_join(mouse_human,      by = c("mouse", "human"))
man_rm <- resolve(manual_rm) %>% dplyr::anti_join(rat_mouse_direct, by = c("rat", "mouse"))

rat_human        <- dplyr::bind_rows(rat_human,        man_rh %>% dplyr::mutate(source = "manual (X/Y review)"))
mouse_human      <- dplyr::bind_rows(mouse_human,      man_mh %>% dplyr::mutate(source = "manual (X/Y review)"))
rat_mouse_direct <- dplyr::bind_rows(rat_mouse_direct, man_rm %>% dplyr::mutate(source = "manual (X/Y review)"))

message("Manual additions: rat-human ", nrow(man_rh), " | mouse-human ", nrow(man_mh), " | rat-mouse ", nrow(man_rm))

# Genome-wide name-match fill
# Pairs genes with the same symbol (case-insensitive) when: neither has a partner yet, the match is 1:1,
# both are coding or both non-coding, and both are on X, both on Y, or both on autosomes.
name_fill         <- TRUE
exclude_small_rna <- FALSE   # TRUE drops miRNAs/snoRNAs/scaRNAs from the name-match fill
skip_re <- "^LOC|^Gm[0-9]|Rik$|Rikl$|-ps|^RGD[0-9]"

assign("gene_class", function(t) dplyr::case_when(
  is.na(t) ~ "other",
  grepl("protein", t, ignore.case = TRUE) ~ "coding",
  grepl("pseudo",  t, ignore.case = TRUE) ~ "pseudo",
  grepl("other|unknown|region", t, ignore.case = TRUE) ~ "other",
  TRUE ~ "noncoding"
))
assign("sex_chr", function(chr) ifelse(chr %in% c("X", "Y"), chr, "auto"))

chr_col  <- grep("chrom", names(annotation), ignore.case = TRUE, value = TRUE)[1]
type_col <- grep("type",  names(annotation), ignore.case = TRUE, value = TRUE)[1]

rat_genes <- annotation %>%
  dplyr::transmute(rat = as.character(`Gene ID`), rat_symbol = Symbol,
                   rat_chr = .data[[chr_col]], rat_class = gene_class(.data[[type_col]])) %>%
  dplyr::distinct(rat, .keep_all = TRUE)

assign("org_genes", function(db, prefix) {
  ids  <- AnnotationDbi::keys(db, keytype = "ENTREZID")
  info <- suppressWarnings(suppressMessages(
    AnnotationDbi::select(db, keys = ids, keytype = "ENTREZID", columns = c("SYMBOL", "GENETYPE", "CHR"))))
  info %>%
    dplyr::distinct(ENTREZID, .keep_all = TRUE) %>%
    dplyr::transmute(id = ENTREZID, symbol = SYMBOL, chr = CHR, class = gene_class(GENETYPE)) %>%
    stats::setNames(c(prefix, paste0(prefix, c("_symbol", "_chr", "_class"))))
})

assign("name_match", function(target, xg, yg, x, y) {
  xs <- xg %>% dplyr::filter(!.data[[x]] %in% target[[x]]) %>%
    dplyr::mutate(key = toupper(.data[[paste0(x, "_symbol")]]))
  ys <- yg %>% dplyr::filter(!.data[[y]] %in% target[[y]]) %>%
    dplyr::mutate(key = toupper(.data[[paste0(y, "_symbol")]]))
  out <- dplyr::inner_join(xs, ys, by = "key", relationship = "many-to-many") %>%
    dplyr::filter(!is.na(key), !grepl(skip_re, key, ignore.case = TRUE),
                  .data[[paste0(x, "_class")]] == .data[[paste0(y, "_class")]],
                  .data[[paste0(x, "_class")]] %in% c("coding", "noncoding"),
                  sex_chr(.data[[paste0(x, "_chr")]]) == sex_chr(.data[[paste0(y, "_chr")]]))
  if (exclude_small_rna) out <- dplyr::filter(out, !grepl("^MIR|^SNOR|^SCARNA", key))
  out %>%
    dplyr::group_by(.data[[x]]) %>% dplyr::filter(dplyr::n() == 1) %>% dplyr::ungroup() %>%
    dplyr::group_by(.data[[y]]) %>% dplyr::filter(dplyr::n() == 1) %>% dplyr::ungroup()
})

if (name_fill) {
  mouse_genes <- org_genes(org.Mm.eg.db, "mouse")
  human_genes <- org_genes(org.Hs.eg.db, "human")
  
  nm_rh <- name_match(rat_human,        rat_genes,   human_genes, "rat",   "human")
  nm_mh <- name_match(mouse_human,      mouse_genes, human_genes, "mouse", "human")
  nm_rm <- name_match(rat_mouse_direct, rat_genes,   mouse_genes, "rat",   "mouse")
  
  rat_human <- dplyr::bind_rows(rat_human,
                                nm_rh %>% dplyr::select(rat, human, rat_symbol, human_symbol) %>% dplyr::mutate(source = "name match (both unpaired)"))
  mouse_human <- dplyr::bind_rows(mouse_human,
                                  nm_mh %>% dplyr::select(mouse, human, mouse_symbol, human_symbol) %>% dplyr::mutate(source = "name match (both unpaired)"))
  rat_mouse_direct <- dplyr::bind_rows(rat_mouse_direct,
                                       nm_rm %>% dplyr::select(rat, mouse, rat_symbol, mouse_symbol) %>% dplyr::mutate(source = "name match (both unpaired)"))
  
  message("Name-match additions: rat-human ", nrow(nm_rh), " | mouse-human ", nrow(nm_mh), " | rat-mouse ", nrow(nm_rm))
  
  # Everything the name-match fill added, for review
  write.csv(dplyr::bind_rows(`rat-human` = nm_rh, `mouse-human` = nm_mh, `rat-mouse` = nm_rm, .id = "pairing"),
            file.path(base, "R_markdown/ortho_name_match_additions.csv"), row.names = FALSE)
}

#Check key genes, then save 
key_genes <- c("Xist", "Uty", "Zfy1", "Zfy2", "Tspy1", "Ube2q2l", "Kdm5d", "Ddx3y", "Eif2s3y",
               "Usp9x", "Rpgr", "Mbtps2", "Irs4")
rat_human        %>% dplyr::filter(rat_symbol   %in% key_genes | grepl("^Sry", rat_symbol))   %>% print(n = Inf)
mouse_human      %>% dplyr::filter(mouse_symbol %in% key_genes | grepl("^Sry", mouse_symbol)) %>% print(n = Inf)
rat_mouse_direct %>% dplyr::filter(rat_symbol   %in% key_genes | grepl("^Sry", rat_symbol))   %>% print(n = Inf)

dplyr::count(rat_human, source)
dplyr::count(mouse_human, source)
dplyr::count(rat_mouse_direct, source)

saveRDS(rat_human,        file.path(base, "R_markdown/ortho_rat_human.RDS"))
saveRDS(mouse_human,      file.path(base, "R_markdown/ortho_mouse_human.RDS"))
saveRDS(rat_mouse_direct, file.path(base, "R_markdown/ortho_rat_mouse_MGI.RDS"))

# Three-way, built from the final rat-human and mouse-human tables 
three_way <- dplyr::inner_join(rat_human, mouse_human, by = "human", relationship = "many-to-many") %>%
  dplyr::select(rat, mouse, human) %>% dplyr::distinct()
three_way <- add_symbols(three_way)

message("three-way: ", nrow(three_way), " rows")
three_way %>% dplyr::filter(rat_symbol %in% c("Xist", "Uty", "Zfy1") | grepl("^Sry", rat_symbol)) %>% print(n = Inf)

saveRDS(three_way, file.path(base, "R_markdown/ortho_three_way.RDS"))

#16. Mouse DGE and Species overlaps ####
# Mouse FCG: sex-biased genes, then GHE and SCE among sex-biased genes (same pipeline as rat)
# Per study (one tissue each): sex effect in XX females (O) vs XY males (T); GHE/SCE with all four groups, tested
# within the sex-biased genes. Covariates: the study covariates (lung: condition; liver: treatment) where they vary
library(DESeq2)

base <- "/pvol/Manuscript-basis_across_tissues"

mouse_dds_by_study <- readRDS(file.path(base, "FCG_mouse_dds_by_study.rds"))
study_of <- c(lung = "dds_GSE162853", hippocampus = "dds_GSE184098", liver = "dds_GSE202977", spleen = "dds_GSE244866")

# Rebuild a dds from its raw counts, sample information and design only (drops the gene ranges, whose Seqinfo
# class needs Bioconductor >= 3.22); stored size factors are dropped so DESeq() estimates them on each subset
assign("rebuild_dds", function(d) {
  cnt <- d@assays@data[["counts"]]
  cd  <- as.data.frame(d@colData)
  cd$sizeFactor <- NULL
  DESeqDataSetFromMatrix(countData = cnt, colData = cd[colnames(cnt), , drop = FALSE], design = d@design)
})

# Results table with the gene in its own column
assign("with_gene", function(df) data.frame(gene = rownames(df), as.data.frame(df), row.names = NULL))

mouse_pipeline <- lapply(names(study_of), function(tiss) {
  message("\n==== Mouse ", tiss, " (", study_of[[tiss]], ") ====")
  d0 <- rebuild_dds(mouse_dds_by_study[[study_of[[tiss]]]])
  covs0 <- setdiff(all.vars(design(d0)), c("gonads", "chromosomes"))
  
  # Sex effect: XX females (ovaries) vs XY males (testes)
  keep_wt <- (d0$chromosomes == "XX" & d0$gonads == "O") | (d0$chromosomes == "XY" & d0$gonads == "T")
  ds <- d0[, keep_wt]
  ds$sex <- factor(ifelse(ds$gonads == "O", "XX_F", "XY_M"), levels = c("XX_F", "XY_M"))
  for (v in covs0) ds[[v]] <- droplevels(factor(as.character(ds[[v]])))
  keep <- rowSums(counts(ds) >= 10) >= min(table(ds$sex))
  ds <- ds[keep, ]
  covs_s <- covs0[vapply(covs0, function(v) nlevels(ds[[v]]) > 1, logical(1))]
  design(ds) <- as.formula(paste("~", paste(c(covs_s, "sex"), collapse = " + ")))
  message(tiss, " - sex effect design: ", deparse(design(ds)), " | genes: ", nrow(ds))
  ds <- DESeq(ds, quiet = TRUE)
  res_wt <- as.data.frame(results(ds, contrast = c("sex", "XY_M", "XX_F")))
  sb_genes <- rownames(res_wt)[which(!is.na(res_wt$padj) & res_wt$padj < 0.05)]
  
  # GHE/SCE: XX and XY with both gonad types; fitted on all filtered genes, tested within the sex-biased genes
  dg <- d0[, d0$chromosomes %in% c("XX", "XY")]
  dg$chromosomes <- droplevels(factor(as.character(dg$chromosomes)))
  dg$gonads      <- droplevels(factor(as.character(dg$gonads)))
  for (v in covs0) dg[[v]] <- droplevels(factor(as.character(dg[[v]])))
  group4 <- interaction(dg$gonads, dg$chromosomes, drop = TRUE)
  keep <- rowSums(counts(dg) >= 10) >= min(table(group4))
  dg <- dg[keep, ]
  covs_g <- covs0[vapply(covs0, function(v) nlevels(dg[[v]]) > 1, logical(1))]
  design(dg) <- as.formula(paste("~", paste(c(covs_g, "gonads", "chromosomes"), collapse = " + ")))
  message(tiss, " - GHE/SCE design: ", deparse(design(dg)), " | genes: ", nrow(dg))
  dg <- DESeq(dg, quiet = TRUE)
  ghe_all <- as.data.frame(results(dg, contrast = c("gonads", "T", "O")))
  sce_all <- as.data.frame(results(dg, contrast = c("chromosomes", "XY", "XX")))
  
  sb_present <- intersect(sb_genes, rownames(dg))
  ghe <- ghe_all[sb_present, ]; ghe$padj <- p.adjust(ghe$pvalue, method = "BH")
  sce <- sce_all[sb_present, ]; sce$padj <- p.adjust(sce$pvalue, method = "BH")
  
  message(tiss, " - sex-biased: ", length(sb_genes), " | of ", length(sb_present), " sex-biased: ",
          sum(ghe$padj < 0.05, na.rm = TRUE), " GHE, ", sum(sce$padj < 0.05, na.rm = TRUE), " SCE")
  
  list(study = study_of[[tiss]], sex_dds = ds, ghe_sce_dds = dg, res_wt = res_wt, sb_genes = sb_genes,
       ghe = ghe, sce = sce, ghe_all = ghe_all, sce_all = sce_all,
       formulas = c(sex_effect = deparse(design(ds)), SCE_GHE = deparse(design(dg))))
})
names(mouse_pipeline) <- names(study_of)

# Results file (same layout as the earlier mouse results file: tissue > study > section > table, gene column)
mouse_results <- lapply(mouse_pipeline, function(x) {
  out <- list(list(sex_effect             = list(sex = with_gene(x$res_wt)),
                   main_SCE_GHE           = list(GHE = with_gene(x$ghe), SCE = with_gene(x$sce)),
                   main_SCE_GHE_all_genes = list(GHE = with_gene(x$ghe_all), SCE = with_gene(x$sce_all)),
                   sb_genes               = x$sb_genes,
                   formulas               = x$formulas))
  names(out) <- x$study
  out
})
saveRDS(mouse_results, file.path(base, "FCG_mouse_results_by_tissue.RDS"))

# Fitted models (same layout as the earlier mouse dds file: tissue > study, sex_effect, SCE_GHE, formulas)
mouse_fitted <- lapply(mouse_pipeline, function(x)
  list(study = x$study, sex_effect = x$sex_dds, SCE_GHE = x$ghe_sce_dds, formulas = x$formulas))
saveRDS(mouse_fitted, file.path(base, "FCG_mouse_dds_fitted_by_tissue.rds"))

# Summary per tissue
do.call(rbind, lapply(names(mouse_pipeline), function(t) {
  x <- mouse_pipeline[[t]]
  data.frame(tissue = t, sex_design = x$formulas[["sex_effect"]], n_XX_F = sum(x$sex_dds$sex == "XX_F"),
             n_XY_M = sum(x$sex_dds$sex == "XY_M"), genes_tested_sex = sum(!is.na(x$res_wt$padj)),
             n_sb_genes = length(x$sb_genes), GHE_SCE_design = x$formulas[["SCE_GHE"]],
             n_GHE = sum(x$ghe$padj < 0.05, na.rm = TRUE), n_SCE = sum(x$sce$padj < 0.05, na.rm = TRUE))
}))


#species overlap
library(dplyr)
library(purrr)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(org.Mm.eg.db)

base <- "/pvol/Manuscript-basis_across_tissues"
fdr  <- 0.05

vg          <- readRDS(file.path(base, "R_markdown/venn_groups.RDS"))
venn_groups <- vg$venn_groups; tissue_map <- vg$tissue_map; venn_order <- vg$venn_order
FCG_MOUSE_lm_stats        <- readRDS(file.path(base, "FCG_mouse_four_tissues_lm_stats.RDS"))
GHE_SCE_sbgenes_by_tissue <- readRDS(file.path(base, "R_markdown/GHE_SCE_sbgenes_by_tissue.RDS"))
rat_anno   <- read.delim(file.path(base, "RN_8_anno.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
rat_id2sym <- setNames(rat_anno$Symbol, as.character(rat_anno$`Gene ID`))

# Gene symbol for Entrez IDs in a species
assign("sym_of", function(ids, sp) {
  if (sp == "rat") return(unname(rat_id2sym[ids]))
  db <- if (sp == "human") org.Hs.eg.db else org.Mm.eg.db
  unname(suppressMessages(mapIds(db, keys = unique(ids), keytype = "ENTREZID", column = "SYMBOL", multiVals = "first"))[ids])
})
assign("hs_chr", function(ids) unname(suppressWarnings(suppressMessages(
  mapIds(org.Hs.eg.db, keys = unique(ids), keytype = "ENTREZID", column = "CHR", multiVals = "first")))[ids]))

# GHE / SCE status in a rodent (rat from your results; mouse from the FCG mouse padj)
assign("rodent_status", function(sym, sp, tiss) {
  if (sp == "rat") {
    ref <- GHE_SCE_sbgenes_by_tissue[[tissue_map$rat[tissue_map$tissue == tiss]]]
    ghe <- ref$GHE_DEGs; sce <- ref$SCE_DEGs
  } else {
    x <- FCG_MOUSE_lm_stats[[tissue_map$mouse[tissue_map$tissue == tiss]]]
    x <- x[[grep("^dds", names(x), value = TRUE)]]
    assign("pick", function(tb) { tb <- as.data.frame(tb); tb$gene[!is.na(tb$padj) & tb$padj < fdr] })
    ghe <- pick(x$main_SCE_GHE$GHE); sce <- pick(x$main_SCE_GHE$SCE)
  }
  case_when(sym %in% ghe & sym %in% sce ~ "Both", sym %in% ghe ~ "GHE", sym %in% sce ~ "SCE", TRUE ~ "Neither")
})

shared_genes <- map_dfr(venn_order, function(tiss) {
  gr <- venn_groups[[tiss]]
  e  <- gr$entries %>% filter(region == paste(gr$species, collapse = "&"))
  if (nrow(e) == 0) return(NULL)
  nd <- gr$nodes %>% filter(group %in% e$group, deg) %>% mutate(id = sub("^[a-z]+:", "", node))
  nd$sym <- NA_character_
  for (sp in unique(nd$species)) { i <- nd$species == sp; nd$sym[i] <- sym_of(nd$id[i], sp) }
  nd$hchr <- ifelse(nd$species == "human", hs_chr(nd$id), NA)
  
  map_dfr(e$group, function(g) {
    gn  <- nd %>% filter(group == g)
    out <- tibble(tissue = tiss,
                  human_gene = paste(unique(gn$sym[gn$species == "human"]), collapse = "/"),
                  human_chr  = paste(unique(na.omit(gn$hchr)), collapse = "/"),
                  direction  = ifelse(e$dir[e$group == g] == "up_F", "female-biased", "male-biased"))
    for (sp in intersect(c("rat", "mouse"), gr$species)) {
      s <- unique(gn$sym[gn$species == sp])
      out[[paste0(sp, "_gene")]]   <- paste(s, collapse = "/")
      out[[paste0(sp, "_status")]] <- paste(unique(rodent_status(s, sp, tiss)), collapse = "/")
    }
    out
  })
}) %>%
  mutate(chr_type = case_when(human_chr == "X" ~ "X", human_chr == "Y" ~ "Y", TRUE ~ "autosome")) %>%
  dplyr::select(tissue, human_gene, chr_type, human_chr, direction, any_of(c("rat_gene", "rat_status", "mouse_gene", "mouse_status")))

# 1. TPM2 in spleen
shared_genes %>% filter(human_gene == "TPM2")

# 2. All shared genes, autosomal first
shared_genes %>% arrange(chr_type != "autosome", tissue) %>% print(n = Inf, width = Inf)

# 3. Candidates: autosomal shared genes that are GHE (or both) in at least one rodent
View(shared_genes %>%
       filter(chr_type == "autosome",
              grepl("GHE|Both", coalesce(rat_status, "")) | grepl("GHE|Both", coalesce(mouse_status, ""))) %>%
       print(n = Inf, width = Inf))

# load and save dds for mouse and humans, the ones needed
# Plain copies of the GTEx and FCG mouse spleen/lung models (ordinary matrices, readable without Seqinfo)
library(DESeq2)

base <- "/pvol/Manuscript-basis_across_tissues"

# FCG mouse models from the updated mouse dds: sex effect, GHE/SCE and interaction, saved together by tissue
mouse_lm           <- readRDS(file.path(base, "FCG_mouse_four_tissues_lm_stats.RDS"))
mouse_dds_by_study <- readRDS(file.path(base, "FCG_mouse_dds_by_study.rds"))

# Element of a list by name, ignoring capitalization (NULL if absent)
assign("get_ci", function(x, nm) {
  hit <- names(x)[tolower(names(x)) == tolower(nm)]
  if (length(hit) == 0) return(NULL)
  x[[hit[1]]]
})

# Three models per study, fitted on the genes kept after filtering (the genes in the mouse results file);
# covariates (e.g. condition, treatment) taken from the GHE/SCE design in the dds.
# Sex effect: XX females with ovaries vs XY males with testes only (the samples with a sex label)
assign("fit_mouse_models", function(d, genes_keep) {
  d <- d[intersect(genes_keep, rownames(d)), ]
  covs <- setdiff(all.vars(design(d)), c("gonads", "chromosomes"))
  f <- c(sex_effect  = paste("~", paste(c(covs, "sex"), collapse = " + ")),
         SCE_GHE     = paste(deparse(design(d)), collapse = ""),
         Interaction = paste("~", paste(c(covs, "chromosomes * gonads"), collapse = " + ")))
  fits <- lapply(names(f), function(m) {
    dd <- d
    if (m == "sex_effect") {
      dd <- dd[, !is.na(dd$sex)]
      dd$sex <- factor(dd$sex, levels = c("Female", "Male"))
      for (v in covs) if (is.factor(dd[[v]])) dd[[v]] <- droplevels(dd[[v]])
    }
    design(dd) <- as.formula(f[[m]])
    DESeq(dd, quiet = TRUE)
  })
  names(fits) <- names(f)
  c(fits, list(formulas = f))
})

mouse_models <- lapply(names(mouse_lm), function(tiss) {
  ref_all <- mouse_lm[[tiss]][[grep("^dds", names(mouse_lm[[tiss]]), value = TRUE)]]
  genes_keep <- as.data.frame(get_ci(get_ci(ref_all, "main_SCE_GHE"), "SCE"))$gene
  s <- names(mouse_dds_by_study)[toupper(names(mouse_dds_by_study)) ==
                                   toupper(grep("^dds", names(mouse_lm[[tiss]]), value = TRUE))]
  c(list(study = s), fit_mouse_models(mouse_dds_by_study[[s]], genes_keep))
})
names(mouse_models) <- names(mouse_lm)

# Check: refitted results match the updated mouse results file (correlation of log2FC, identical DEGs at FDR < 0.05);
# if a table or coefficient is not found, the available names are printed instead
checks <- list(list(model = "sex_effect",  section = "sex_effect",          table = "sex",         coef = "^sex"),
               list(model = "SCE_GHE",     section = "main_SCE_GHE",        table = "GHE",         coef = "^gonads"),
               list(model = "SCE_GHE",     section = "main_SCE_GHE",        table = "SCE",         coef = "^chromosomes"),
               list(model = "Interaction", section = "interaction_SCE_GHE", table = "interaction", coef = "^chromosomes.*\\.gonads"))
for (tiss in names(mouse_models)) {
  ref_all <- mouse_lm[[tiss]][[grep("^dds", names(mouse_lm[[tiss]]), value = TRUE)]]
  for (ck in checks) {
    d       <- mouse_models[[tiss]][[ck$model]]
    coef_nm <- grep(ck$coef, resultsNames(d), value = TRUE)[1]
    sec     <- get_ci(ref_all, ck$section)
    tb      <- if (is.null(sec)) NULL else get_ci(sec, ck$table)
    if (is.null(tb) || is.na(coef_nm)) {
      cat(sprintf("%-12s %-11s %-12s NOT FOUND\n   results file sections: %s\n   tables in section: %s\n   model coefficients: %s\n",
                  tiss, ck$model, ck$table, paste(names(ref_all), collapse = ", "),
                  if (is.null(sec)) "(section missing)" else paste(names(sec), collapse = ", "),
                  paste(resultsNames(d), collapse = ", ")))
      next
    }
    tb      <- as.data.frame(tb)
    lfc_col <- intersect(c("log2FoldChange", "log2FC", "logFC"), names(tb))[1]
    r       <- as.data.frame(results(d, name = coef_nm))
    g       <- intersect(tb$gene, rownames(r))
    sig_refit <- rownames(r)[which(r$padj < 0.05)]
    sig_file  <- tb$gene[which(tb$padj < 0.05)]
    cat(sprintf("%-12s %-11s %-12s r = %.4f  DEGs refit %5d  file %5d  identical %s\n",
                tiss, ck$model, ck$table, cor(r[g, "log2FoldChange"], tb[[lfc_col]][match(g, tb$gene)]),
                length(sig_refit), length(sig_file), setequal(sig_refit, sig_file)))
  }
}

saveRDS(mouse_models, file.path(base, "FCG_mouse_dds_fitted_by_tissue.rds"))

assign("to_plain", function(d) {
  mm  <- attr(d, "modelMatrix")
  cnt <- tryCatch(counts(d), error = function(e) d@assays@data[["counts"]])
  mc  <- tryCatch(as.data.frame(mcols(d)), error = function(e) as.data.frame(d@rowRanges@elementMetadata))
  cf  <- as.matrix(mc[, colnames(mm), drop = FALSE])
  rownames(cf) <- rownames(cnt)
  list(counts      = cnt,
       sizeFactors = d@colData$sizeFactor,
       colData     = as.data.frame(d@colData),
       modelMatrix = mm,
       coef        = cf)
})

saveRDS(lapply(gtex_dds[c("spleen", "lung")], to_plain),
        file.path(base, "GTEx_v11_spleen_lung_plain.rds"))

saveRDS(lapply(mouse_models[c("spleen", "lung")], function(x) to_plain(x$SCE_GHE)),
        file.path(base, "FCG_mouse_SCE_GHE_spleen_lung_plain.rds"))
#17. XCI across species (general and tissue-specific)####

#mouse- general and tissue specific- Andergassen eLife 2017
library(dplyr)
library(tidyr)
library(readxl)

base <- "/pvol/Manuscript-basis_across_tissues"

# Andergassen et al., epiblast-derived tissues sheet (header on row 3; adjust skip/sheet if needed)
anderg <- read_excel(file.path(base, "eLife_mouse_XCI_escapees.xlsx"), sheet = 4, skip = 2)

mouse_tissue_map <- c(aSp = "spleen", aLu = "lung", aLM = "muscle", aBr = "brain",
                      aLi = "liver", aHe = "heart", aTh = "thymus")

mouse_escape_long <- anderg %>%
  dplyr::select(name, ends_with(" tag")) %>%
  pivot_longer(-name, names_to = "code", values_to = "tag") %>%
  mutate(code = sub(" tag$", "", code), gene = sub("\\*$", "", name)) %>%
  dplyr::filter(code %in% names(mouse_tissue_map)) %>%
  mutate(tissue = mouse_tissue_map[code],
         escape = tag == "BAE",
         informative = !tag %in% c("NI", "excluded", NA)) %>%
  dplyr::select(gene, tissue, tag, escape, informative)

# General mouse escapees: escape in any adult tissue
mouse_general <- mouse_escape_long %>% dplyr::filter(escape) %>% dplyr::distinct(gene) %>% dplyr::pull(gene)

dplyr::count(mouse_escape_long %>% dplyr::filter(escape), tissue)   # escapees per adult tissue
length(mouse_general)

saveRDS(mouse_escape_long, file.path(base, "R_markdown/mouse_xci_andergassen_long.RDS"))

#human general - Tukianinen Nature 2017
library(dplyr)
library(readxl)

base <- "/pvol/Manuscript-basis_across_tissues"

# Tukiainen et al. 2017, Supplementary Table 13 (reported XCI status + new escape calls)
tuk13 <- read_excel(file.path(base, "Tukiainen_human_general_escapees_Suppl.Table.13.xlsx"))

human_xci <- tuk13 %>%
  transmute(ensembl        = sub("\\..*", "", `Gene ID`),
            gene           = `Gene name`,
            region         = Region,
            reported       = tolower(`Reported XCI status`),
            new_escape     = !is.na(`Possible new call for escape (support from several analyses)`) &
              `Possible new call for escape (support from several analyses)` != "",
            across_tissues = `XCI across tissues`) %>%
  mutate(status = case_when(reported == "escape" | new_escape ~ "escape",
                            reported == "variable"            ~ "variable",
                            reported == "inactive"            ~ "inactive",
                            TRUE                              ~ "unknown"),
         tissue_heterogeneous = grepl("heterogeneous", across_tissues, ignore.case = TRUE))

table(human_xci$reported, useNA = "ifany")   # check the categories
table(human_xci$status, human_xci$region)    # final status, PAR vs nonPAR

# Lists (non-PAR only)
human_general_escape   <- human_xci %>% dplyr::filter(status == "escape",   region == "nonPAR") %>% dplyr::pull(gene)
human_general_variable <- human_xci %>% dplyr::filter(status == "variable", region == "nonPAR") %>% dplyr::pull(gene)
human_new_escape       <- human_xci %>% dplyr::filter(new_escape) %>% dplyr::pull(gene)

length(human_general_escape); length(human_general_variable); human_new_escape

saveRDS(human_xci, file.path(base, "R_markdown/human_xci_status_tukiainen.RDS"))

#human tissue-specific escape - eLife nmXCI females (Gylemo)
library(dplyr)
library(readxl)

base <- "/pvol/Manuscript-basis_across_tissues"

min_total_reads <- 0   # minimum reads for a call (0 = keep all, as in the consistency check; 10 to filter)

elife_d <- read_excel(file.path(base, "elife_human_escapees_Gylemo.xlsx"), sheet = 4)

# Per gene x tissue: escape = allelic expression <= 0.4 (>= 10% from the inactive X) in all women with data;
# women disagree = variable; no woman escapes = not escaping
human_gt <- elife_d %>%
  dplyr::filter(totalCount >= min_total_reads) %>%
  group_by(gene, PAR, tissue_id) %>%
  summarise(n_women = n(),
            n_escape = sum(allelic_expression <= 0.4),
            .groups = "drop") %>%
  mutate(status = case_when(n_escape == n_women ~ "Escape", n_escape == 0 ~ "Not escaping", TRUE ~ "Variable"))

dplyr::count(human_gt, status)
unique(human_gt$tissue_id)   # check tissue names used for matching below

#
# General XCI escapees across species: rat escapees vs human (Tukiainen) and mouse (Andergassen)
library(dplyr)
library(purrr)
library(AnnotationDbi)
library(org.Hs.eg.db)

base <- "/pvol/Manuscript-basis_across_tissues"

x_escape_all      <- readRDS(file.path(base, "R_markdown/x_escape_all_tissues.RDS"))
escapee_list      <- readRDS(file.path(base, "R_markdown/xci_escapee_list_by_tissue.RDS"))
human_xci         <- readRDS(file.path(base, "R_markdown/human_xci_status_tukiainen.RDS"))
mouse_escape_long <- readRDS(file.path(base, "R_markdown/mouse_xci_andergassen_long.RDS"))
rat_human         <- readRDS(file.path(base, "R_markdown/ortho_rat_human.RDS"))
rat_mouse         <- readRDS(file.path(base, "R_markdown/ortho_rat_mouse_MGI.RDS"))
rat_anno          <- read.delim(file.path(base, "RN_8_anno.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
rat_sym2id        <- setNames(as.character(rat_anno$`Gene ID`), rat_anno$Symbol)

# Rat: every X-linked gene tested per tissue, and whether it escapes there (Xist excluded: not an escapee)
rat_calls <- x_escape_all %>%
  dplyr::filter(!is.na(padj_X), gene != "Xist") %>%
  dplyr::distinct(tissue, gene) %>%
  mutate(escape = map2_lgl(tissue, gene, ~ .y %in% escapee_list[[.x]]))
rat_ids <- tibble(gene = unique(rat_calls$gene)) %>% mutate(rat = unname(rat_sym2id[gene]))

# Human status of each rat gene's ortholog(s), matched by Ensembl ID
hs_ens <- suppressMessages(mapIds(org.Hs.eg.db, keys = unique(na.omit(rat_human$human)), keytype = "ENTREZID",
                                  column = "ENSEMBL", multiVals = "first"))
human_by_rat <- rat_ids %>%
  left_join(dplyr::distinct(rat_human, rat, human), by = "rat", relationship = "many-to-many") %>%
  mutate(ensembl = unname(hs_ens[human])) %>%
  left_join(dplyr::select(human_xci, ensembl, human_gene = gene, region, status), by = "ensembl", relationship = "many-to-many") %>%
  group_by(gene) %>%
  summarise(human_gene   = paste(unique(na.omit(human_gene)), collapse = "/"),
            human_status = { s <- na.omit(status)
            if ("escape" %in% s) "escape" else if ("variable" %in% s) "variable"
            else if ("inactive" %in% s) "inactive" else "no data" },
            human_PAR    = any(region == "PAR", na.rm = TRUE),
            .groups = "drop")

# Mouse status of each rat gene's ortholog(s): escape in any adult tissue / informative but not escaping / no data
mouse_status <- mouse_escape_long %>%
  group_by(gene) %>%
  summarise(mouse_status = case_when(any(escape, na.rm = TRUE)      ~ "escape",
                                     any(informative, na.rm = TRUE) ~ "not escaping",
                                     TRUE                           ~ "no data"),
            .groups = "drop")
mouse_by_rat <- rat_ids %>%
  left_join(dplyr::distinct(rat_mouse, rat, mouse_symbol), by = "rat", relationship = "many-to-many") %>%
  left_join(mouse_status, by = c("mouse_symbol" = "gene")) %>%
  group_by(gene) %>%
  summarise(mouse_gene   = paste(unique(na.omit(mouse_symbol)), collapse = "/"),
            mouse_status = { s <- na.omit(mouse_status)
            if ("escape" %in% s) "escape" else if ("not escaping" %in% s) "not escaping" else "no data" },
            .groups = "drop")

# One row per rat tissue x tested X gene, with human and mouse status
xci_gene_table <- rat_calls %>%
  left_join(human_by_rat, by = "gene") %>%
  left_join(mouse_by_rat, by = "gene")

# Human enrichment per rat tissue: are rat escapees more often human escapees than other tested X genes? (Fisher)
xci_human_tests <- xci_gene_table %>%
  dplyr::filter(human_status %in% c("escape", "variable", "inactive"), !human_PAR) %>%
  group_by(tissue) %>%
  group_modify(~ {
    strict  <- fisher.test(table(factor(.x$escape, c(TRUE, FALSE)), factor(.x$human_status == "escape", c(TRUE, FALSE))))
    lenient <- fisher.test(table(factor(.x$escape, c(TRUE, FALSE)),
                                 factor(.x$human_status %in% c("escape", "variable"), c(TRUE, FALSE))))
    tibble(n_tested = nrow(.x), n_rat_escapees = sum(.x$escape),
           n_rat_esc_human_escape   = sum(.x$escape & .x$human_status == "escape"),
           n_rat_esc_human_variable = sum(.x$escape & .x$human_status == "variable"),
           or_strict  = unname(strict$estimate),  p_strict  = strict$p.value,
           or_lenient = unname(lenient$estimate), p_lenient = lenient$p.value)
  }) %>%
  ungroup() %>%
  mutate(padj_strict = p.adjust(p_strict, method = "BH"), padj_lenient = p.adjust(p_lenient, method = "BH"))

# Rat escapees per tissue by whether they are known escapees in human and/or mouse (overlap counts)
xci_summary <- xci_gene_table %>%
  dplyr::filter(escape, !human_PAR) %>%
  mutate(category = case_when(human_status == "escape" & mouse_status == "escape" ~ "human & mouse",
                              human_status == "escape"                            ~ "human only",
                              mouse_status == "escape"                            ~ "mouse only",
                              human_status == "no data" & mouse_status == "no data" ~ "no data",
                              TRUE                                                ~ "rat only")) %>%
  dplyr::count(tissue, category, name = "n_genes")

xci_human_tests
xci_summary

saveRDS(list(gene_table = xci_gene_table, human_tests = xci_human_tests, summary = xci_summary),
        file.path(base, "R_markdown/xci_general_across_species.RDS"))

# XCI escape across species: rat (X dosage), human (general: Tukiainen; tissue-specific: eLife nmXCI females), mouse (Andergassen)
library(dplyr)
library(tidyr)
library(purrr)
library(writexl)
library(org.Mm.eg.db)

status_levels <- c("Escape", "Variable", "Not escaping")

# Human brain region labels (eLife tissue codes); any other brain code keeps its own name
human_brain_labels <- c("brain-ante" = "anterior cingulate", "brain-caud" = "caudate",
                        "brain-cehe" = "cerebellar hemisphere", "brain-cere" = "cerebellum",
                        "brain-cort" = "cortex", "brain-spin" = "spinal cord")
brain_label <- function(code) ifelse(code %in% names(human_brain_labels), human_brain_labels[code], sub("^brain-", "", code))

# Rat: escape / not escaping per tissue; SN and PFC grouped under brain
rat_long <- x_escape_all %>%
  dplyr::filter(!is.na(padj_X)) %>%
  dplyr::distinct(tissue, gene) %>%
  mutate(status = ifelse(map2_lgl(tissue, gene, ~ .y %in% escapee_list[[.x]]), "Escape", "Not escaping"),
         region = dplyr::recode(tissue, "substantia nigra" = "SN", PFC = "PFC", .default = NA_character_),
         tissue = ifelse(tissue %in% c("substantia nigra", "PFC"), "brain", tissue)) %>%
  transmute(species = "rat", species_gene = gene, tissue, region, status)
rat_general <- rat_long %>%
  group_by(species, species_gene) %>%
  summarise(status = ifelse(any(status == "Escape"), "Escape", "Not escaping"), .groups = "drop") %>%
  mutate(tissue = "general", region = NA_character_)

# Human PAR genes (pseudoautosomal location), from Tukiainen
par_genes <- human_xci %>% dplyr::filter(region == "PAR") %>% dplyr::pull(gene) %>% unique()

# Human tissue-specific (eLife only): matched tissues plus all brain regions
human_long <- human_gt %>%
  mutate(tissue = case_when(tissue_id == "spleen"       ~ "spleen",
                            tissue_id == "lung"         ~ "lung",
                            grepl("^muscle", tissue_id) ~ "muscle",
                            grepl("^kidney", tissue_id) ~ "kidney",
                            grepl("^brain", tissue_id)  ~ "brain",
                            TRUE                        ~ NA_character_),
         region = ifelse(tissue == "brain", brain_label(tissue_id), NA_character_)) %>%
  dplyr::filter(!is.na(tissue)) %>%
  transmute(species = "human", species_gene = gene, tissue, region, status)

# Human general (Tukiainen only): escape / variable / inactive; unknown status left as no data
human_general <- human_xci %>%
  dplyr::filter(status %in% c("escape", "variable", "inactive")) %>%
  transmute(species = "human", species_gene = gene, tissue = "general", region = NA_character_,
            status = dplyr::recode(status, escape = "Escape", variable = "Variable", inactive = "Not escaping"))

# Mouse (Andergassen): adult spleen, lung, muscle and whole brain; general = escape in any adult tissue
mouse_all <- mouse_escape_long %>%
  transmute(species = "mouse", species_gene = gene, tissue,
            status = case_when(escape ~ "Escape", informative ~ "Not escaping", TRUE ~ "No data")) %>%
  dplyr::filter(status != "No data")
mouse_long <- mouse_all %>%
  dplyr::filter(tissue %in% c("spleen", "lung", "muscle", "brain")) %>%
  mutate(region = ifelse(tissue == "brain", "whole brain", NA_character_))
mouse_general <- mouse_all %>%
  group_by(species, species_gene) %>%
  summarise(status = ifelse(any(status == "Escape"), "Escape", "Not escaping"), .groups = "drop") %>%
  mutate(tissue = "general", region = NA_character_)

# One gene key per row across species: the human symbol (via orthologs), otherwise the species' own symbol
mouse_human <- readRDS(file.path(base, "R_markdown/ortho_mouse_human.RDS"))

rat2hs <- rat_human %>% dplyr::filter(!is.na(rat_symbol), !is.na(human_symbol)) %>%
  dplyr::distinct(rat_symbol, human_symbol) %>% arrange(rat_symbol, human_symbol) %>%
  group_by(rat_symbol) %>% dplyr::slice(1) %>% ungroup()
mm2hs <- mouse_human %>% dplyr::filter(!is.na(mouse_symbol), !is.na(human_symbol)) %>%
  dplyr::distinct(mouse_symbol, human_symbol) %>% arrange(mouse_symbol, human_symbol) %>%
  group_by(mouse_symbol) %>% dplyr::slice(1) %>% ungroup()

xci_long <- bind_rows(
  bind_rows(rat_long, rat_general) %>% left_join(rat2hs, by = c("species_gene" = "rat_symbol")) %>%
    mutate(key = coalesce(human_symbol, species_gene)) %>% dplyr::select(-human_symbol),
  bind_rows(mouse_long, mouse_general) %>% left_join(mm2hs, by = c("species_gene" = "mouse_symbol")) %>%
    mutate(key = coalesce(human_symbol, species_gene)) %>% dplyr::select(-human_symbol),
  bind_rows(human_long, human_general) %>% mutate(key = species_gene)
) %>%
  # one status per key x species x tissue x region (if several genes share a key, Escape > Variable > Not escaping)
  group_by(key, species, tissue, region) %>%
  summarise(status = status_levels[min(match(status, status_levels))],
            species_gene = paste(sort(unique(species_gene)), collapse = "/"), .groups = "drop") %>%
  mutate(PAR = key %in% par_genes)

# XIST is expressed only from the inactive X and is not an escapee: excluded
xci_long <- xci_long %>% dplyr::filter(key != "XIST")

# Escapees: escape in any species, any tissue
esc_keys <- xci_long %>% dplyr::filter(status == "Escape") %>% dplyr::distinct(key) %>% dplyr::pull(key)

# Rodent orthologs not on that species' X: label "Not X-linked" (escape from XCI does not apply)
rat_chr <- setNames(as.character(rat_anno$Chromosome), rat_anno$Symbol)
mm_chr  <- suppressWarnings(suppressMessages(mapIds(org.Mm.eg.db, keys = unique(na.omit(mouse_human$mouse_symbol)),
                                                    keytype = "SYMBOL", column = "CHR", multiVals = "first")))

rat_notX <- rat_human %>%
  dplyr::filter(!is.na(human_symbol), !is.na(rat_symbol), human_symbol %in% esc_keys) %>%
  dplyr::distinct(human_symbol, rat_symbol) %>%
  mutate(on_X = grepl("\\bX\\b", rat_chr[rat_symbol])) %>%
  group_by(human_symbol) %>%
  summarise(any_X = any(on_X), species_gene = paste(rat_symbol, collapse = "/"), .groups = "drop") %>%
  dplyr::filter(!any_X)

mouse_notX <- mouse_human %>%
  dplyr::filter(!is.na(human_symbol), !is.na(mouse_symbol), human_symbol %in% esc_keys) %>%
  dplyr::distinct(human_symbol, mouse_symbol) %>%
  mutate(on_X = grepl("\\bX\\b", mm_chr[mouse_symbol])) %>%
  group_by(human_symbol) %>%
  summarise(any_X = any(on_X), species_gene = paste(mouse_symbol, collapse = "/"), .groups = "drop") %>%
  dplyr::filter(!any_X)

rat_cols   <- tibble(tissue = c("spleen", "lung", "kidney", "muscle", "brain", "brain", "general"),
                     region = c(NA, NA, NA, NA, "SN", "PFC", NA))
mouse_cols <- tibble(tissue = c("spleen", "lung", "muscle", "brain", "general"),
                     region = c(NA, NA, NA, "whole brain", NA))

notX_rows <- bind_rows(
  tidyr::crossing(rat_notX   %>% dplyr::select(key = human_symbol, species_gene), rat_cols)   %>% mutate(species = "rat"),
  tidyr::crossing(mouse_notX %>% dplyr::select(key = human_symbol, species_gene), mouse_cols) %>% mutate(species = "mouse")
) %>%
  mutate(status = "Not X-linked", PAR = key %in% par_genes) %>%
  dplyr::anti_join(xci_long, by = c("key", "species", "tissue", "region"))

xci_long <- bind_rows(xci_long, notX_rows)

rat_notX
mouse_notX

# Conservation scores: species with general escape, species x tissue columns with escape,
# and tissues where the gene escapes in all three species / in at least two (brain: any region within a species)
tissue_conservation <- xci_long %>%
  dplyr::filter(key %in% esc_keys, tissue != "general") %>%
  group_by(key, tissue, species) %>%
  summarise(escape = any(status == "Escape"), .groups = "drop") %>%
  group_by(key, tissue) %>%
  summarise(n_sp = sum(escape), .groups = "drop") %>%
  group_by(key) %>%
  summarise(n_tissues_3sp = sum(n_sp == 3), n_tissues_2sp = sum(n_sp >= 2), .groups = "drop")

xci_scores <- xci_long %>%
  dplyr::filter(key %in% esc_keys) %>%
  group_by(key) %>%
  summarise(n_species_escape = sum(tissue == "general" & status == "Escape"),
            n_tissue_escape  = sum(tissue != "general" & status == "Escape"),
            n_tissue_data    = sum(tissue != "general" & status != "Not X-linked"),
            .groups = "drop") %>%
  mutate(frac_tissue_escape = n_tissue_escape / pmax(n_tissue_data, 1)) %>%
  left_join(tissue_conservation, by = "key") %>%
  mutate(across(c(n_tissues_3sp, n_tissues_2sp), ~ coalesce(.x, 0L)))

# General figures: by species with escape, then by tissue-level conservation
rank_general <- xci_scores %>%
  arrange(desc(n_species_escape), desc(n_tissues_3sp), desc(n_tissues_2sp), desc(n_tissue_escape), key) %>%
  dplyr::pull(key)
# Tissue figures: by tissues where all three species escape, then two species, then total escape
rank_tissue <- xci_scores %>%
  arrange(desc(n_tissues_3sp), desc(n_tissues_2sp), desc(n_tissue_escape), key) %>%
  dplyr::pull(key)

head(xci_scores %>% dplyr::slice(match(rank_general, key)), 15)
head(xci_scores %>% dplyr::slice(match(rank_tissue, key)), 15)

# Supplementary table: one row per escapee; status per tissue (and brain region) and species, plus general
col_order <- xci_long %>%
  dplyr::filter(key %in% esc_keys) %>%
  dplyr::distinct(tissue, region, species) %>%
  mutate(tissue  = factor(tissue, levels = c("spleen", "lung", "kidney", "muscle", "brain", "general")),
         species = factor(species, levels = c("rat", "mouse", "human"))) %>%
  arrange(tissue, species, region) %>%
  mutate(col = paste(tissue, ifelse(is.na(region), "", paste0(region, "_")), species, sep = "_") %>% sub("__", "_", .))

gene_names <- xci_long %>% dplyr::filter(key %in% esc_keys) %>%
  dplyr::distinct(key, species, species_gene) %>%
  group_by(key, species) %>% summarise(g = paste(unique(species_gene), collapse = "/"), .groups = "drop") %>%
  pivot_wider(names_from = species, values_from = g, names_glue = "{species}_gene")

matched_wide <- xci_long %>%
  dplyr::filter(key %in% esc_keys) %>%
  left_join(col_order %>% mutate(tissue = as.character(tissue), species = as.character(species)),
            by = c("tissue", "region", "species")) %>%
  dplyr::select(key, col, status) %>%
  pivot_wider(names_from = col, values_from = status) %>%
  left_join(gene_names, by = "key") %>%
  left_join(xci_scores, by = "key") %>%
  mutate(PAR = key %in% par_genes) %>%
  dplyr::select(gene = key, any_of(c("rat_gene", "mouse_gene", "human_gene")), PAR,
                n_species_escape, n_tissues_3sp, n_tissues_2sp, n_tissue_escape, any_of(col_order$col)) %>%
  mutate(across(any_of(col_order$col), ~ coalesce(.x, "No data"))) %>%
  dplyr::slice(match(rank_general, gene))

human_all_tissues <- human_gt %>% dplyr::filter(gene != "XIST") %>% dplyr::select(gene, PAR, tissue_id, status) %>%
  pivot_wider(names_from = tissue_id, values_from = status, values_fill = "No data")
mouse_all_tissues <- mouse_escape_long %>%
  dplyr::filter(gene != "Xist") %>%
  transmute(gene, tissue, status = case_when(escape ~ "Escape", informative ~ "Not escaping", TRUE ~ "No data")) %>%
  dplyr::distinct(gene, tissue, .keep_all = TRUE) %>%
  pivot_wider(names_from = tissue, values_from = status, values_fill = "No data")

readme <- data.frame(Item = c(
  "Title", "Description", "Rat", "Human (general)", "Human (tissue-specific)", "Mouse", "Tissue matching", "Gene matching",
  "Status values", "Ranking", "", "SHEETS", "matched_tissues", "human_all_tissues", "mouse_all_tissues"
), Description = c(
  "Supplementary Table SX. X-chromosome inactivation (XCI) escape across tissues in rat, mouse and human",
  "Escape status of X-linked genes that escape XCI in at least one species and tissue, in tissues matched across species and in general (any tissue).",
  "Escape inferred from increasing expression with X-chromosome number (DESeq2 X-dosage effect, FDR < 0.05, > 10% increase per additional X), per tissue; general escape = escape in at least one tissue.",
  "Combined XCI status from Tukiainen et al. 2017 (Supplementary Table 13): reported XCI status (escape, variable, inactive) plus new escape calls; genes of unknown status shown as no data. PAR flag from the same table.",
  "Allele-specific expression in three females with non-mosaic XCI (eLife nmXCI study, Supplementary file 1D): escape in a tissue when allelic expression <= 0.4 (>= 10% of expression from the inactive X) in all females with data for that tissue; variable when females disagree.",
  "Allele-specific expression in adult mouse tissues (Andergassen et al., epiblast-derived tissues): escape = biallelic expression (BAE); not escaping = informative monoallelic expression; genes not listed or not informative = no data. General escape = escape in any adult tissue.",
  "Spleen, lung and muscle in all species; kidney in rat and human (kidney cortex); brain: rat SN and PFC, mouse whole brain, and all human brain regions available, each in its own column.",
  "Genes matched across species by their human ortholog symbol (rat-human and mouse-human ortholog tables); genes without a human ortholog keep their own symbol. XIST/Xist, expressed only from the inactive X, is excluded.",
  "Escape, Variable (human general: variable in Tukiainen et al.; human tissue-specific: females disagree), Not escaping, Not X-linked (rodent ortholog not on the X chromosome, e.g. orthologs of human PAR genes), No data (not measured, or no ortholog).",
  "n_species_escape: number of species with general escape; n_tissues_3sp / n_tissues_2sp: number of tissues (brain counted once, any region) in which the gene escapes in all three / at least two species; n_tissue_escape: number of species x tissue (or brain region) columns with escape. Rows ordered by n_species_escape, then n_tissues_3sp, n_tissues_2sp and n_tissue_escape.",
  "", "",
  "One row per escapee: gene names per species, PAR flag, ranking columns, and status per tissue (brain: per region) and species, plus general status.",
  "Human escape status in all tissues assessed in the nmXCI females.",
  "Mouse escape status in all adult tissues assessed by Andergassen et al."
))

write_xlsx(list(README = readme, matched_tissues = matched_wide,
                human_all_tissues = human_all_tissues, mouse_all_tissues = mouse_all_tissues),
           file.path(base, "SUPP_material/TableSX_XCI_escape_across_species.xlsx"))

saveRDS(list(long = xci_long, scores = xci_scores, esc_keys = esc_keys, par_genes = par_genes,
             rank_general = rank_general, rank_tissue = rank_tissue),
        file.path(base, "R_markdown/xci_escape_across_species.RDS"))

#18. Evolutionary constraint of sex-biased, GHE and SCE genes (gnomAD LOEUF)####
library(dplyr)
library(tidyr)
library(purrr)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(writexl)

base <- "/pvol/Manuscript-basis_across_tissues"

# gnomAD v4.1.2 constraint metrics (block-gzipped TSV)
gnomad_raw <- read.delim(gzfile(file.path(base, "gnomad.v4.1.2.constraint_metrics.tsv.bgz")),
                         stringsAsFactors = FALSE, check.names = FALSE)
names(gnomad_raw)   # check column names

# Column names differ between gnomAD versions
col_loeuf <- intersect(c("lof.oe_ci.upper", "oe_lof_upper"), names(gnomad_raw))[1]
col_pli   <- intersect(c("lof.pLI", "pLI"), names(gnomad_raw))[1]
col_canon <- intersect(c("mane_select", "canonical"), names(gnomad_raw))[1]
col_ens   <- intersect(c("gene_id"), names(gnomad_raw))[1]
stopifnot(!is.na(col_loeuf))

gnomad <- gnomad_raw
if (!is.na(col_canon)) gnomad <- gnomad %>% dplyr::filter(.data[[col_canon]] %in% c(TRUE, "true", "TRUE"))
gnomad <- gnomad %>%
  transmute(symbol  = gene,
            ensembl = if (!is.na(col_ens)) sub("\\..*", "", .data[[col_ens]]) else NA_character_,
            LOEUF   = suppressWarnings(as.numeric(.data[[col_loeuf]])),
            pLI     = if (!is.na(col_pli)) suppressWarnings(as.numeric(.data[[col_pli]])) else NA_real_) %>%
  dplyr::filter(!is.na(LOEUF))

gnomad_by_ens <- gnomad %>% dplyr::filter(!is.na(ensembl)) %>% group_by(ensembl) %>%
  slice_min(LOEUF, n = 1, with_ties = FALSE) %>% ungroup() %>% dplyr::select(ensembl, LOEUF_e = LOEUF, pLI_e = pLI)
gnomad_by_sym <- gnomad %>% group_by(symbol) %>%
  slice_min(LOEUF, n = 1, with_ties = FALSE) %>% ungroup() %>% dplyr::select(symbol, LOEUF_s = LOEUF, pLI_s = pLI)

# Rat genes -> one-to-one human orthologs -> gnomAD constraint (Ensembl first, symbol as fallback)
rat_human  <- readRDS(file.path(base, "R_markdown/ortho_rat_human.RDS"))
rat_anno   <- read.delim(file.path(base, "RN_8_anno.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
rat_sym2id <- setNames(as.character(rat_anno$`Gene ID`), rat_anno$Symbol)

rh11 <- rat_human %>%
  dplyr::filter(!is.na(rat), !is.na(human)) %>%
  dplyr::distinct(rat, human, human_symbol) %>%
  group_by(human) %>% dplyr::filter(dplyr::n_distinct(rat) == 1) %>%
  group_by(rat) %>% dplyr::filter(dplyr::n_distinct(human) == 1) %>%
  ungroup() %>% dplyr::distinct(rat, .keep_all = TRUE)

rh11$ensembl   <- unname(suppressMessages(mapIds(org.Hs.eg.db, keys = rh11$human, keytype = "ENTREZID",
                                                 column = "ENSEMBL", multiVals = "first")))
rh11$human_chr <- unname(suppressWarnings(suppressMessages(mapIds(org.Hs.eg.db, keys = rh11$human, keytype = "ENTREZID",
                                                                  column = "CHR", multiVals = "first"))))

rat_constraint <- rh11 %>%
  left_join(gnomad_by_ens, by = "ensembl") %>%
  left_join(gnomad_by_sym, by = c("human_symbol" = "symbol")) %>%
  mutate(LOEUF = coalesce(LOEUF_e, LOEUF_s), pLI = coalesce(pLI_e, pLI_s),
         autosomal = !is.na(human_chr) & !human_chr %in% c("X", "Y", "MT")) %>%
  dplyr::select(rat, human, human_symbol, human_chr, autosomal, LOEUF, pLI)

# Gene groups per tissue (mutually exclusive), among genes tested in the WT sex comparison
sex_effect_by_tissue      <- readRDS(file.path(base, "R_markdown/sex_effect_by_tissue.RDS"))
GHE_SCE_sbgenes_by_tissue <- readRDS(file.path(base, "R_markdown/GHE_SCE_sbgenes_by_tissue.RDS"))
tissues <- intersect(names(sex_effect_by_tissue), names(GHE_SCE_sbgenes_by_tissue))

group_levels <- c("Not sex-biased", "Sex-biased (all)", "Sex-biased, neither GHE nor SCE", "GHE", "SCE", "GHE & SCE")

constraint_gene_table <- map_dfr(tissues, function(tiss) {
  res    <- as.data.frame(sex_effect_by_tissue[[tiss]]$res_wt)
  tested <- rownames(res)[!is.na(res$padj)]
  sb     <- sex_effect_by_tissue[[tiss]]$sb_genes
  ghe    <- GHE_SCE_sbgenes_by_tissue[[tiss]]$GHE_DEGs
  sce    <- GHE_SCE_sbgenes_by_tissue[[tiss]]$SCE_DEGs
  tibble(tissue = tiss, gene = tested) %>%
    mutate(group = case_when(gene %in% ghe & gene %in% sce ~ "GHE & SCE",
                             gene %in% ghe                 ~ "GHE",
                             gene %in% sce                 ~ "SCE",
                             gene %in% sb                  ~ "Sex-biased, neither GHE nor SCE",
                             TRUE                          ~ "Not sex-biased"))
}) %>%
  mutate(rat = unname(rat_sym2id[gene])) %>%
  inner_join(rat_constraint, by = "rat") %>%
  dplyr::filter(!is.na(LOEUF))

# Pooled across tissues: a gene's group combines all tissues
constraint_pooled <- constraint_gene_table %>%
  group_by(gene, human_symbol, human_chr, autosomal, LOEUF, pLI) %>%
  summarise(any_ghe = any(group %in% c("GHE", "GHE & SCE")),
            any_sce = any(group %in% c("SCE", "GHE & SCE")),
            any_sb  = any(group != "Not sex-biased"), .groups = "drop") %>%
  mutate(group = case_when(any_ghe & any_sce ~ "GHE & SCE",
                           any_ghe           ~ "GHE",
                           any_sce           ~ "SCE",
                           any_sb            ~ "Sex-biased, neither GHE nor SCE",
                           TRUE              ~ "Not sex-biased"),
         tissue = "all tissues")

# Expression per gene and tissue (DESeq2 baseMean, WT comparison, log10); pooled = mean across tissues
expr_tbl <- map_dfr(tissues, function(tiss) {
  res <- as.data.frame(sex_effect_by_tissue[[tiss]]$res_wt)
  tibble(tissue = tiss, gene = rownames(res), log10_expr = log10(res$baseMean + 1))
})
expr_mean <- expr_tbl %>% group_by(gene) %>% summarise(log10_expr = mean(log10_expr, na.rm = TRUE), .groups = "drop")

constraint_gene_table <- constraint_gene_table %>% left_join(expr_tbl, by = c("tissue", "gene"))
constraint_pooled     <- constraint_pooled %>% left_join(expr_mean, by = "gene")

# Add "Sex-biased (all)": every sex-biased gene, regardless of GHE / SCE (overlaps the subgroups)
assign("add_all_sb", function(d) {
  bind_rows(d, d %>% dplyr::filter(group != "Not sex-biased") %>% mutate(group = "Sex-biased (all)")) %>%
    mutate(group = factor(group, levels = group_levels))
})

# Expression-adjusted LOEUF: residual from LOEUF ~ log10 expression, shifted back to the mean LOEUF
# Pooled: per gene set (all / autosomal); per tissue: within each tissue
pooled_adjusted <- map_dfr(c("all genes", "autosomal genes"), function(set) {
  d <- constraint_pooled %>% dplyr::filter(!is.na(log10_expr))
  if (set == "autosomal genes") d <- dplyr::filter(d, autosomal)
  fit <- lm(LOEUF ~ log10_expr, data = d)
  d %>% mutate(gene_set = set, LOEUF_adj = residuals(fit) + mean(d$LOEUF))
}) %>% add_all_sb()

tissue_adjusted <- constraint_gene_table %>%
  dplyr::filter(!is.na(log10_expr)) %>%
  group_by(tissue) %>%
  mutate(LOEUF_adj = residuals(lm(LOEUF ~ log10_expr)) + mean(LOEUF)) %>%
  ungroup() %>%
  add_all_sb()

constraint_gene_table <- add_all_sb(constraint_gene_table)
constraint_pooled     <- add_all_sb(constraint_pooled)

# Unadjusted Wilcoxon tests of LOEUF; all genes and autosomal genes
comparisons <- list(c("Sex-biased (all)", "Not sex-biased"), c("GHE", "SCE"),
                    c("GHE", "Not sex-biased"), c("SCE", "Not sex-biased"),
                    c("GHE & SCE", "Not sex-biased"), c("Sex-biased, neither GHE nor SCE", "Not sex-biased"))

constraint_tests <- map_dfr(c("all genes", "autosomal genes"), function(set) {
  d_all <- bind_rows(constraint_gene_table %>% mutate(tissue = as.character(tissue)), constraint_pooled)
  if (set == "autosomal genes") d_all <- dplyr::filter(d_all, autosomal)
  map_dfr(unique(d_all$tissue), function(tiss) {
    d <- dplyr::filter(d_all, tissue == tiss)
    map_dfr(comparisons, function(cmp) {
      a <- d$LOEUF[d$group == cmp[1]]; b <- d$LOEUF[d$group == cmp[2]]
      if (length(a) < 5 || length(b) < 5) return(NULL)
      tibble(gene_set = set, tissue = tiss, group_1 = cmp[1], group_2 = cmp[2],
             n_1 = length(a), n_2 = length(b), median_LOEUF_1 = median(a), median_LOEUF_2 = median(b),
             p = wilcox.test(a, b)$p.value)
    })
  })
}) %>%
  group_by(gene_set) %>% mutate(padj = p.adjust(p, method = "BH")) %>% ungroup()

# Expression check: linear models of LOEUF on group, without and with log10 expression (pooled, one row per gene)
expr_pooled <- constraint_pooled %>%
  dplyr::filter(group != "Sex-biased (all)", !is.na(log10_expr)) %>%
  mutate(group = droplevels(group))

expr_pooled %>%
  group_by(group) %>%
  summarise(n = n(), median_log10_expr = median(log10_expr), median_LOEUF = median(LOEUF), .groups = "drop")
cor.test(expr_pooled$LOEUF, expr_pooled$log10_expr, method = "spearman")

# One row per group term: estimates and p-values without and with expression as covariate
assign("model_rows", function(data, formula_unadj, formula_adj, comparison, term_prefix, set) {
  cu <- summary(lm(formula_unadj, data = data))$coefficients
  ca <- summary(lm(formula_adj,   data = data))$coefficients
  terms <- grep(term_prefix, rownames(ca), value = TRUE)
  tibble(gene_set = set, comparison = paste0(comparison, sub(term_prefix, "", terms)),
         n = nrow(data),
         estimate_unadjusted = cu[terms, "Estimate"], p_unadjusted = cu[terms, "Pr(>|t|)"],
         estimate_adjusted   = ca[terms, "Estimate"], p_adjusted   = ca[terms, "Pr(>|t|)"])
})

constraint_expr_models <- map_dfr(c("all genes", "autosomal genes"), function(set) {
  d <- if (set == "autosomal genes") dplyr::filter(expr_pooled, autosomal) else expr_pooled
  bind_rows(
    model_rows(d %>% mutate(sb = factor(group != "Not sex-biased", levels = c(FALSE, TRUE))),
               LOEUF ~ sb, LOEUF ~ sb + log10_expr, "Sex-biased (all) vs Not sex-biased", "^sbTRUE$", set),
    model_rows(d %>% dplyr::filter(group %in% c("GHE", "SCE")) %>% mutate(group = factor(group, levels = c("SCE", "GHE"))),
               LOEUF ~ group, LOEUF ~ group + log10_expr, "GHE vs SCE", "^groupGHE$", set),
    model_rows(d %>% mutate(group = relevel(group, ref = "Not sex-biased")),
               LOEUF ~ group, LOEUF ~ group + log10_expr, "vs Not sex-biased: ", "^group", set)
  )
}) %>%
  mutate(comparison = sub("^vs Not sex-biased: (.*)$", "\\1 vs Not sex-biased", comparison)) %>%
  group_by(gene_set) %>%
  mutate(padj_unadjusted = p.adjust(p_unadjusted, method = "BH"),
         padj_adjusted   = p.adjust(p_adjusted, method = "BH")) %>%
  ungroup()

print(constraint_expr_models, width = Inf)

saveRDS(list(gene_table = constraint_gene_table, pooled = constraint_pooled, tests = constraint_tests,
             pooled_adjusted = pooled_adjusted, tissue_adjusted = tissue_adjusted, models = constraint_expr_models),
        file.path(base, "R_markdown/constraint_gnomad.RDS"))

# Supplementary table
readme <- data.frame(Item = c(
  "Title", "Description", "Constraint metric", "Orthologs", "Gene groups", "Pooled analysis", "Expression adjustment",
  "Tests", "Autosomal genes", "", "SHEETS", "gene_constraint", "pooled_constraint", "expression_adjusted_models", "wilcoxon_tests"
), Description = c(
  "Supplementary Table SX. Evolutionary constraint of sex-biased, GHE and SCE genes",
  "Tolerance to loss-of-function variation (gnomAD v4.1.2) of the human orthologs of rat genes, compared between gene groups defined by sex bias and its hormonal or chromosomal origin.",
  "LOEUF (upper bound of the observed/expected ratio of loss-of-function variants; lower = more constrained) and pLI, from the gnomAD constraint metrics (canonical/MANE transcripts).",
  "One-to-one rat-human orthologs, matched to gnomAD by Ensembl gene ID, with gene symbol as fallback.",
  "Per tissue, among genes tested in the wild-type sex comparison: Not sex-biased; Sex-biased (all), every sex-biased gene; and the mutually exclusive subgroups Sex-biased, neither GHE nor SCE; GHE; SCE; and GHE & SCE.",
  "Each gene assigned one group across all tissues: GHE & SCE if GHE in any tissue and SCE in any tissue; otherwise GHE, SCE, sex-biased neither GHE nor SCE, or not sex-biased; Sex-biased (all) = any sex-biased group.",
  "Expression = log10(DESeq2 baseMean + 1) in the wild-type comparison (pooled: mean across tissues). Group differences were tested by linear regression of LOEUF on group with and without log10 expression as a covariate; expression-adjusted LOEUF = residual from LOEUF ~ log10 expression plus the mean LOEUF.",
  "Linear models (unadjusted and expression-adjusted), Benjamini-Hochberg correction across comparisons within each gene set; two-sided Wilcoxon rank-sum tests of unadjusted LOEUF, Benjamini-Hochberg correction within each gene set.",
  "Genes on human autosomes only (excluding X, Y and mitochondrial genes), to account for different constraint estimates of X-linked genes.",
  "", "",
  "One row per tissue x gene x group: rat gene, human ortholog, chromosome, group, expression, LOEUF and pLI (sex-biased genes appear in both their subgroup and Sex-biased (all)).",
  "One row per gene x group with its pooled group across tissues and mean expression.",
  "Group effects on LOEUF from linear models without and with expression as covariate (estimate: difference in LOEUF; negative = more constrained).",
  "Wilcoxon tests of unadjusted LOEUF per tissue and pooled, for all genes and autosomal genes."
))

write_xlsx(list(README = readme,
                gene_constraint = constraint_gene_table %>% dplyr::select(tissue, rat_gene = gene, human_gene = human_symbol, human_chr, autosomal, group, log10_expr, LOEUF, pLI),
                pooled_constraint = constraint_pooled %>% dplyr::select(rat_gene = gene, human_gene = human_symbol, human_chr, autosomal, group, log10_expr, LOEUF, pLI),
                expression_adjusted_models = constraint_expr_models,
                wilcoxon_tests = constraint_tests),
           file.path(base, "SUPP_material/TableSX_constraint_gnomAD.xlsx"))

# 19. GWAS enrichment ####
#(performed blast between genomes first in bash)
library(rtracklayer)
library(dplyr)
library(tibble)
library(readr)
library(Biostrings)

rat_vs_human <- read_tsv("~/Desktop/pvol/Manuscript-basis_across_tissues/rat_vs_human.tsv",
                         col_names = c("rat_id","human_id","pident","length","evalue","bitscore"))
human_vs_rat <- read_tsv("~/Desktop/pvol/Manuscript-basis_across_tissues/human_vs_rat.tsv",
                         col_names = c("human_id","rat_id","pident","length","evalue","bitscore"))

rat_best <- rat_vs_human %>% group_by(rat_id) %>% slice_max(bitscore, n = 1, with_ties = FALSE)
human_best <- human_vs_rat %>% group_by(human_id) %>% slice_max(bitscore, n = 1, with_ties = FALSE)

reciprocal_hits <- rat_best %>%
  inner_join(human_best, by = c("rat_id", "human_id"))

message("Total reciprocal best hit ortholog pairs (no identity threshold): ", nrow(reciprocal_hits))

gtf_gr <- import("~/Desktop/pvol/Manuscript-basis_across_tissues/GCF_036323735.1_GRCr8_genomic.gtf.gz", format = "gtf")

rat_protein_to_gene <- as.data.frame(gtf_gr) %>%
  filter(type == "CDS") %>%
  select(gene, protein_id) %>%
  filter(!is.na(protein_id)) %>%
  distinct()

message("Total protein_id -> gene mappings: ", nrow(rat_protein_to_gene))

ortholog_map <- reciprocal_hits %>%
  left_join(rat_protein_to_gene, by = c("rat_id" = "protein_id"))

n_total <- nrow(ortholog_map)
n_matched <- sum(!is.na(ortholog_map$gene))
message("Rat protein -> gene matched: ", n_matched, " / ", n_total, " (", round(100*n_matched/n_total, 1), "%)")

ortholog_map <- ortholog_map %>%
  filter(!is.na(gene)) %>%
  transmute(rat_gene = gene, human_protein_id = human_id, pident = pident.x)

ortholog_map <- ortholog_map %>%
  mutate(human_accession = sub("^sp\\|([^|]+)\\|.*", "\\1", human_protein_id))

human_seqs <- readAAStringSet("~/Desktop/pvol/Manuscript-basis_across_tissues/human_uniprot_canonical.fasta")
headers <- names(human_seqs)

human_id_map <- tibble(
  human_accession = sub("^sp\\|([^|]+)\\|.*", "\\1", headers),
  human_gene = sub(".*GN=([^ ]+).*", "\\1", headers)
) %>%
  mutate(human_gene = ifelse(grepl("GN=", headers), human_gene, NA_character_))

ortholog_map <- ortholog_map %>%
  left_join(human_id_map, by = "human_accession") %>%
  transmute(rat_gene, human_gene, human_accession, pident)

message("Rows with a human gene symbol: ", sum(!is.na(ortholog_map$human_gene)), 
        " / ", nrow(ortholog_map))

saveRDS(ortholog_map, "/pvol/Manuscript-basis_across_tissues/R_markdown/rat_human_ortholog_map.RDS")

head(ortholog_map)
summary(ortholog_map$pident)

# 20. Balancing X and Y dosage effects across all genes ####
# 1) original model (all animals): results for every gene
# 2) check: same model fitted in animals with ovaries only (X and Y dosage crossed, gonad term dropped)
# Also the correlation between the X and Y estimates expected from each design alone
library(DESeq2)
library(dplyr)
library(tibble)

base <- "/pvol/Manuscript-basis_across_tissues"
XY_dosage_sbSCE_by_tissue <- readRDS(file.path(base, "R_markdown/XY_dosage_sbSCE_by_tissue.RDS"))
rat_anno <- read.delim(file.path(base, "RN_8_anno.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
sym2chr  <- setNames(as.character(rat_anno$Chromosome), rat_anno$Symbol)

x_coef          <- "numbX"
y_coef          <- "numbY"
gonad_var       <- "gonads"   # O = ovaries, T = testes
run_ovary_check <- TRUE

# Correlation between the X and Y dosage estimates expected from the design alone (no biology)
assign("design_cor", function(design_formula, cd) {
  mm <- model.matrix(design_formula, cd)
  cov2cor(solve(crossprod(mm)))[x_coef, y_coef]
})

# Same model refitted in animals with ovaries only (gonad term dropped, plus any term with one level left)
assign("fit_ovaries", function(dds) {
  keep <- colData(dds)[[gonad_var]] == "O"
  cd <- droplevels(as.data.frame(colData(dds))[keep, , drop = FALSE])
  tl <- attr(terms(design(dds)), "term.labels")
  ok <- vapply(tl, function(tm) {
    v <- all.vars(stats::reformulate(tm))
    !any(v %in% gonad_var) && all(vapply(v, function(vv) length(unique(cd[[vv]])) > 1, logical(1)))
  }, logical(1))
  f  <- stats::reformulate(tl[ok])
  mm <- model.matrix(f, cd)
  if (qr(mm)$rank < ncol(mm)) stop("design not full rank: ", paste(deparse(f), collapse = ""))
  d <- suppressMessages(DESeqDataSetFromMatrix(counts(dds)[, keep], colData = cd, design = f))
  d <- DESeq(d, quiet = TRUE)
  list(dds = d, formula = paste(deparse(f), collapse = ""), cd = cd, f = f)
})

# X and Y dosage results for every gene in a fitted model
assign("gene_table", function(d, tiss, model) {
  rx <- results(d, name = x_coef)
  ry <- results(d, name = y_coef)
  tibble(tissue = tiss, model = model, gene = rownames(d), chr = unname(sym2chr[rownames(d)]),
         X_lfc = rx$log2FoldChange, X_se = rx$lfcSE, X_padj = rx$padj,
         Y_lfc = ry$log2FoldChange, Y_se = ry$lfcSE, Y_padj = ry$padj)
})

all_genes   <- list()
design_info <- list()
for (tiss in names(XY_dosage_sbSCE_by_tissue)) {
  dds <- XY_dosage_sbSCE_by_tissue[[tiss]]$dds
  message(tiss, ": ", nrow(dds), " genes in the saved model, ", sum(is.na(sym2chr[rownames(dds)])), " without a chromosome")
  
  all_genes[[length(all_genes) + 1]] <- gene_table(dds, tiss, "All animals")
  design_info[[length(design_info) + 1]] <- tibble(
    tissue = tiss, model = "All animals", formula = paste(deparse(design(dds)), collapse = ""),
    design_r = design_cor(design(dds), as.data.frame(colData(dds))))
  
  if (run_ovary_check) {
    fo <- try(fit_ovaries(dds), silent = TRUE)
    if (inherits(fo, "try-error")) {
      message(tiss, " / ovaries only: NOT FITTED - ", conditionMessage(attr(fo, "condition")))
      next
    }
    all_genes[[length(all_genes) + 1]] <- gene_table(fo$dds, tiss, "Ovaries only")
    design_info[[length(design_info) + 1]] <- tibble(
      tissue = tiss, model = "Ovaries only", formula = fo$formula, design_r = design_cor(fo$f, fo$cd))
  }
}

all_genes   <- bind_rows(all_genes)
design_info <- bind_rows(design_info)
print(design_info, n = Inf, width = Inf)
dplyr::count(all_genes, tissue, model)

saveRDS(list(genes = all_genes, design = design_info, x_coef = x_coef, y_coef = y_coef),
        file.path(base, "R_markdown/XY_dosage_all_genes.RDS"))

# 21. Balancing GHE and SCE across all autosomal genes ####
library(DESeq2)
library(dplyr)
library(purrr)
library(tibble)

base <- "/pvol/Manuscript-basis_across_tissues"
GHE_SCE_sbgenes_by_tissue <- readRDS(file.path(base, "R_markdown/GHE_SCE_sbgenes_by_tissue.RDS"))

# Correlation between the GHE and SCE estimates expected from the model design alone (no biology)
assign("design_cor", function(dds) {
  M  <- model.matrix(design(dds), data = as.data.frame(colData(dds)))
  cn <- colnames(M)
  if (any(grepl(":", cn))) stop("Design contains an interaction term; GHE and SCE are not main effects")
  g <- grep("^gonads", cn); s <- grep("^chromosomes", cn)
  if (length(g) != 1 || length(s) != 1) stop("Expected one gonads and one chromosomes coefficient: ", paste(cn, collapse = ", "))
  V <- solve(crossprod(M))
  sign_g <- ifelse(grepl("T$", cn[g]), 1, -1)     # orient as testes vs ovaries
  sign_s <- ifelse(grepl("XY$", cn[s]), 1, -1)    # orient as XY vs XX
  sign_g * sign_s * V[g, s] / sqrt(V[g, g] * V[s, s])
})

gene_list   <- list()
design_list <- list()

for (tiss in names(GHE_SCE_sbgenes_by_tissue)) {
  dds <- GHE_SCE_sbgenes_by_tissue[[tiss]]$dds
  message(tiss, ": design ", paste(deparse(design(dds)), collapse = ""))
  
  # GHE (testes vs ovaries) and SCE (XY vs XX) for all expressed genes; FDR across all genes
  rg  <- results(dds, contrast = c("gonads", "T", "O"))
  rs  <- results(dds, contrast = c("chromosomes", "XY", "XX"))
  chr <- if ("Chromosome" %in% names(mcols(dds))) as.character(mcols(dds)$Chromosome) else NA_character_
  
  gene_list[[tiss]] <- tibble(tissue = tiss, gene = rownames(dds), chr = chr,
                              GHE_lfc = rg$log2FoldChange, GHE_padj = rg$padj,
                              SCE_lfc = rs$log2FoldChange, SCE_padj = rs$padj)
  design_list[[tiss]] <- tibble(tissue = tiss, design_r = design_cor(dds))
}

GHE_SCE_all_genes <- list(genes = bind_rows(gene_list), design = bind_rows(design_list))
print(GHE_SCE_all_genes$design)
saveRDS(GHE_SCE_all_genes, file.path(base, "R_markdown/GHE_SCE_all_genes.RDS"))

## Sensitivity analysis: X and Y dosage coded as numeric (main model) vs as factors####
# Among SCE genes, as in the main paper; FDR recalculated within the SCE gene subset
library(DESeq2)
library(dplyr)
library(tibble)

base <- "/pvol/Manuscript-basis_across_tissues"
XY_dosage_sbSCE_by_tissue <- readRDS(file.path(base, "R_markdown/XY_dosage_sbSCE_by_tissue.RDS"))

fdr    <- 0.05
x_coef <- "numbX"
y_coef <- "numbY"

# BH within the SCE gene subset (same approach as padj_SCE_subset)
assign("bh", function(p) p.adjust(p, method = "BH"))

gene_tabs <- list()
deg_tabs  <- list()
for (tiss in names(XY_dosage_sbSCE_by_tissue)) {
  x   <- XY_dosage_sbSCE_by_tissue[[tiss]]
  dds <- x$dds
  sce <- intersect(x$SCE_candidate_genes, rownames(dds))
  if (length(sce) == 0) { message(tiss, ": no SCE genes, skipped"); next }
  
  # Numeric coding: the saved main model
  rn_x <- results(dds, name = x_coef)
  rn_y <- results(dds, name = y_coef)
  
  # Factor coding: same design with X and Y dosage as factors
  cd <- as.data.frame(colData(dds))
  cd$X_f <- factor(cd[[x_coef]])
  cd$Y_f <- factor(cd[[y_coef]], levels = sort(unique(cd[[y_coef]])))
  tl     <- attr(terms(design(dds)), "term.labels")
  tl_f   <- replace(replace(tl, tl == x_coef, "X_f"), tl == y_coef, "Y_f")
  f_full <- stats::reformulate(tl_f)
  f_red  <- stats::reformulate(setdiff(tl_f, "Y_f"))
  mm     <- model.matrix(f_full, cd)
  if (qr(mm)$rank < ncol(mm)) { message(tiss, ": factor design not full rank, skipped"); next }
  
  d <- suppressMessages(DESeqDataSetFromMatrix(counts(dds), colData = cd, design = f_full))
  d <- DESeq(d, quiet = TRUE)
  rnames <- resultsNames(d)
  message(tiss, ": factor model coefficients: ", paste(rnames, collapse = ", "))
  
  rf_x   <- results(d, name = "X_f_2_vs_1")
  rf_y10 <- results(d, name = "Y_f_1_vs_0")
  rf_y21 <- if ("Y_f_2_vs_0" %in% rnames) results(d, contrast = list("Y_f_2_vs_0", "Y_f_1_vs_0")) else NULL
  d_lrt  <- nbinomLRT(d, reduced = f_red, quiet = TRUE)
  rf_lrt <- results(d_lrt)
  
  gt <- tibble(
    tissue    = tiss,
    gene      = sce,
    X_num_lfc = rn_x[sce, "log2FoldChange"], X_num_p = rn_x[sce, "pvalue"],
    X_fac_lfc = rf_x[sce, "log2FoldChange"], X_fac_p = rf_x[sce, "pvalue"],
    Y_num_lfc = rn_y[sce, "log2FoldChange"], Y_num_p = rn_y[sce, "pvalue"],
    Y10_lfc   = rf_y10[sce, "log2FoldChange"], Y10_p = rf_y10[sce, "pvalue"],
    Y21_lfc   = if (is.null(rf_y21)) NA_real_ else rf_y21[sce, "log2FoldChange"],
    Y21_p     = if (is.null(rf_y21)) NA_real_ else rf_y21[sce, "pvalue"],
    Ylrt_p    = rf_lrt[sce, "pvalue"]
  ) %>%
    mutate(across(ends_with("_p"), bh, .names = "{sub('_p$', '_padj', .col)}"))
  gene_tabs[[tiss]] <- gt
  
  sig <- function(p) sum(!is.na(p) & p < fdr)
  deg_tabs[[tiss]] <- tibble(
    tissue                 = tiss,
    SCE_genes              = length(sce),
    X_original_DEGs        = length(intersect(x$X_DEGs, sce)),
    X_numeric              = sig(gt$X_num_padj),
    X_factor_2vs1          = sig(gt$X_fac_padj),
    Y_original_DEGs        = length(intersect(x$Y_DEGs, sce)),
    Y_numeric              = sig(gt$Y_num_padj),
    Y_factor_overall_LRT   = sig(gt$Ylrt_padj),
    Y_factor_1vs0          = sig(gt$Y10_padj),
    Y_factor_2vs1          = sig(gt$Y21_padj),
    Y_numeric_and_LRT      = sum(gt$Y_num_padj < fdr & gt$Ylrt_padj < fdr, na.rm = TRUE),
    Y_numeric_only         = sum(gt$Y_num_padj < fdr & !(gt$Ylrt_padj < fdr), na.rm = TRUE),
    Y_LRT_only             = sum(!(gt$Y_num_padj < fdr) & gt$Ylrt_padj < fdr, na.rm = TRUE)
  )
}

gene_tabs <- bind_rows(gene_tabs)
deg_tabs  <- bind_rows(deg_tabs)
print(deg_tabs, n = Inf, width = Inf)

saveRDS(list(genes = gene_tabs, degs = deg_tabs, fdr = fdr),
        file.path(base, "R_markdown/XY_dosage_numeric_vs_factor.RDS"))
nf <- readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/XY_dosage_numeric_vs_factor.RDS")
nf$genes %>%
  group_by(tissue) %>%
  summarise(X_both         = sum(X_num_padj < 0.05 & X_fac_padj < 0.05, na.rm = TRUE),
            X_numeric_only = sum(X_num_padj < 0.05 & !(X_fac_padj < 0.05), na.rm = TRUE),
            X_factor_only  = sum(!(X_num_padj < 0.05) & X_fac_padj < 0.05, na.rm = TRUE))

readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/XY_dosage_sensitivity_stats.RDS") %>%
  dplyr::select(analysis, tissue, effect, n, pct_same_sign) %>%
  print(n = Inf)

## Sensitivity analysis: aneuploidy and simply XOvXY XOvXX to estimate dosage since in full model these effects are pooled with trisomy ####
library(DESeq2)
library(dplyr)
library(purrr)
library(tibble)

base <- "/pvol/Manuscript-basis_across_tissues"
XY_dosage_sbSCE_by_tissue <- readRDS(file.path(base, "R_markdown/XY_dosage_sbSCE_by_tissue.RDS"))

assign("is_autosomal", function(chr) !is.na(chr) & chr != "" & !grepl("\\bX\\b|\\bY\\b|MT|Un", chr))

# Contrasts: numerator vs denominator group (chromosomes_gonads), and which pooled effect each is compared with
contrasts_tab <- tribble(
  ~contrast,           ~num,     ~den,     ~effect, ~step,
  "XO to XX (ovaries)",  "XX_O",  "XO_O",  "X",     "monosomy to disomy",
  "XY to XXY (ovaries)", "XXY_O", "XY_O",  "X",     "disomy to trisomy",
  "XO to XY (ovaries)",  "XY_O",  "XO_O",  "Y",     "monosomy to disomy",
  "XX to XXY (ovaries)", "XXY_O", "XX_O",  "Y",     "disomy to trisomy",
  "XY to XYY (testes)",  "XYY_T", "XY_T",  "Y",     "disomy to trisomy"
)

# Refit the X/Y dosage model's data with genotype group as a factor (same animals, genes and size factors)
assign("fit_group_model", function(dds) {
  cd <- as.data.frame(colData(dds))
  dds$group <- factor(paste(cd$chromosomes, cd$gonads, sep = "_"))
  has_batch <- "gen_batch" %in% names(cd) && length(unique(cd$gen_batch)) > 1
  if (has_batch) dds$gen_batch <- droplevels(factor(dds$gen_batch))
  design(dds) <- if (has_batch) ~ gen_batch + group else ~ group
  fit <- try(DESeq(dds, quiet = TRUE), silent = TRUE)
  if (inherits(fit, "try-error")) { message("  model failed: ", as.character(fit)); return(NULL) }
  fit
})

# Agreement of one contrast with the pooled dosage estimate across a gene set
assign("compare_to_pooled", function(contrast_lfc, pooled_lfc) {
  ok <- !is.na(contrast_lfc) & !is.na(pooled_lfc)
  x  <- pooled_lfc[ok]; y <- contrast_lfc[ok]
  if (sum(ok) < 3) return(tibble(n_genes = sum(ok), r = NA_real_, p = NA_real_, slope = NA_real_, slope_se = NA_real_,
                                 pct_same_direction = NA_real_))
  ct  <- cor.test(x, y)
  fit <- summary(lm(y ~ 0 + x))$coefficients
  tibble(n_genes = sum(ok), r = unname(ct$estimate), p = ct$p.value,
         slope = fit[1, 1], slope_se = fit[1, 2],
         pct_same_direction = round(100 * mean(sign(x) == sign(y)), 1))
})

summary_list <- list()
gene_list    <- list()
fits         <- list()

for (tiss in names(XY_dosage_sbSCE_by_tissue)) {
  message(tiss)
  x   <- XY_dosage_sbSCE_by_tissue[[tiss]]
  dds <- fit_group_model(x$dds)
  if (is.null(dds)) next
  fits[[tiss]] <- dds
  groups_present <- levels(dds$group)
  
  for (i in seq_len(nrow(contrasts_tab))) {
    ct <- contrasts_tab[i, ]
    if (!all(c(ct$num, ct$den) %in% groups_present)) { message("  skipped (group missing): ", ct$contrast); next }
    
    res <- results(dds, contrast = c("group", ct$num, ct$den))
    pooled_res <- if (ct$effect == "X") x$res_X else x$res_Y
    degs       <- if (ct$effect == "X") x$X_DEGs else x$Y_DEGs
    degs       <- setdiff(intersect(degs, rownames(res)), "Xist")
    chr        <- as.character(pooled_res[degs, "Chromosome"])
    
    gene_tab <- tibble(tissue = tiss, contrast = ct$contrast, effect = ct$effect, step = ct$step,
                       gene = degs, chromosome = chr,
                       autosomal = is_autosomal(chr),
                       contrast_lfc = res[degs, "log2FoldChange"], contrast_padj = res[degs, "padj"],
                       pooled_lfc = pooled_res[degs, "log2FoldChange"])
    gene_list[[length(gene_list) + 1]] <- gene_tab
    
    for (set in c("All DEGs (excl. Xist)", "Autosomal DEGs")) {
      g <- if (set == "Autosomal DEGs") dplyr::filter(gene_tab, autosomal) else gene_tab
      summary_list[[length(summary_list) + 1]] <- bind_cols(
        tibble(tissue = tiss, contrast = ct$contrast, effect = ct$effect, step = ct$step, gene_set = set,
               n_sig_contrast = sum(!is.na(g$contrast_padj) & g$contrast_padj < 0.05)),
        compare_to_pooled(g$contrast_lfc, g$pooled_lfc))
    }
  }
}

step_summary <- bind_rows(summary_list) %>%
  mutate(across(c(r, slope, slope_se), ~ round(.x, 3)), p = signif(p, 3)) %>%
  arrange(gene_set, effect, tissue, step)
step_genes <- bind_rows(gene_list)

View(step_summary %>% dplyr::select(gene_set, effect, tissue, contrast, step, n_genes, r, slope, slope_se,
                                     pct_same_direction, n_sig_contrast))

saveRDS(list(summary = step_summary, genes = step_genes, contrasts = contrasts_tab),
        file.path(base, "R_markdown/XY_dosage_monosomy_trisomy_steps.RDS"))


## Number generator and random ?s ####
library(dplyr)
library(purrr)

base <- "/pvol/Manuscript-basis_across_tissues"
sex_effect_by_tissue <- readRDS(file.path(base, "R_markdown/sex_effect_by_tissue.RDS"))

# Per tissue: genes tested (non-NA adjusted p) and sex-biased genes (WT XX females vs XY males)
per_tissue <- map_dfr(names(sex_effect_by_tissue), function(tiss) {
  res <- as.data.frame(sex_effect_by_tissue[[tiss]]$res_wt)
  tibble(tissue = tiss,
         n_tested = sum(!is.na(res$padj)),
         n_sex_biased = length(sex_effect_by_tissue[[tiss]]$sb_genes))
})
per_tissue

# Unique genes across all tissues (each gene counted once)
all_tested <- unique(unlist(lapply(sex_effect_by_tissue, function(x) {
  res <- as.data.frame(x$res_wt); rownames(res)[!is.na(res$padj)]
})))
all_sb <- unique(unlist(lapply(sex_effect_by_tissue, `[[`, "sb_genes")))

c(unique_genes_tested = length(all_tested),
  unique_sex_biased   = length(all_sb),
  percent_sex_biased  = round(100 * length(all_sb) / length(all_tested), 1))

# In how many tissues is each sex-biased gene sex-biased?
table(table(unlist(lapply(sex_effect_by_tissue, `[[`, "sb_genes"))))

#Does Rgn have an ARE?
match_mat <- readRDS("/pvol/Manuscript-basis_across_tissues/R_markdown/jaspar_motif_match_matrix.RDS")

# Steroid hormone receptor motifs in your JASPAR set (the AR motif is named "Ar")
sr_motifs <- grep("^(Ar|AR|ESR1|ESR2|Esr1|Esr2|PGR|Pgr|NR3C1|NR3C2)($|::)", colnames(match_mat), value = TRUE)
sr_motifs

# Which of them match the Rgn promoter?
"Rgn" %in% rownames(match_mat)
match_mat["Rgn", sr_motifs, drop = FALSE]

#number of XCI out of total X genes per tissue in rats
library(dplyr)

base <- "/pvol/Manuscript-basis_across_tissues"
x_escape_all <- readRDS(file.path(base, "R_markdown/x_escape_all_tissues.RDS"))
escapee_list <- readRDS(file.path(base, "R_markdown/xci_escapee_list_by_tissue.RDS"))

tibble::as_tibble(x_escape_all) %>%
  dplyr::filter(!is.na(padj_X), gene != "Xist") %>%
  group_by(tissue) %>%
  summarise(x_genes_tested = dplyr::n_distinct(gene),
            escapees = sum(unique(gene) %in% escapee_list[[unique(tissue)]]),
            .groups = "drop") %>%
  mutate(percent_escapees = round(100 * escapees / x_genes_tested, 1)) %>%
  arrange(desc(percent_escapees))

#all XCI escapees across all tissues (run code above first)
# One row per tissue x tested X gene, with its escape status in that tissue (Xist excluded)
gene_tissue <- tibble::as_tibble(x_escape_all) %>%
  dplyr::filter(!is.na(padj_X), gene != "Xist") %>%
  dplyr::distinct(tissue, gene) %>%
  mutate(escape = mapply(function(t, g) g %in% escapee_list[[t]], tissue, gene))

# One row per unique gene: escapee if it escapes in at least one tissue
gene_status <- gene_tissue %>%
  group_by(gene) %>%
  summarise(n_tissues_tested  = dplyr::n(),
            n_tissues_escaped = sum(escape),
            escapee           = any(escape),
            .groups = "drop")

n_tested    <- nrow(gene_status)
n_escapees  <- sum(gene_status$escapee)
n_non_esc   <- sum(!gene_status$escapee)
stopifnot(n_escapees + n_non_esc == n_tested, !any(duplicated(gene_status$gene)))

cat(sprintf("Unique X-linked genes tested in at least one tissue: %d\n", n_tested))
cat(sprintf("Escape in at least one tissue: %d (%.1f%%)\n", n_escapees, 100 * n_escapees / n_tested))
cat(sprintf("Never escape in any tissue tested: %d (%.1f%%)\n", n_non_esc, 100 * n_non_esc / n_tested))

# In how many tissues each escapee escapes (1 = tissue-specific, higher = shared)
table(n_tissues_escaped = gene_status$n_tissues_escaped[gene_status$escapee])
#Fisher test for GHE on X genes % vs autosomal
## X-linked vs autosomal enrichment of GHE genes among sex-biased genes
library(dplyr)
library(purrr)
library(tibble)

base <- "/pvol/Manuscript-basis_across_tissues"
GHE_SCE_sbgenes_by_tissue <- readRDS(file.path(base, "R_markdown/GHE_SCE_sbgenes_by_tissue.RDS"))
sex_effect_by_tissue      <- readRDS(file.path(base, "R_markdown/sex_effect_by_tissue.RDS"))
tissue_order <- names(sort(sapply(sex_effect_by_tissue, function(x) length(x$sb_genes)), decreasing = TRUE))

# Chromosome class, same rules as the chromosome-distribution figure
assign("chr_class", function(chr) {
  chr <- as.character(chr)
  case_when(grepl("\\bY\\b", chr) ~ "Y",
            grepl("\\bX\\b", chr) ~ "X",
            is.na(chr) | chr %in% c("", "Un", "MT") ~ NA_character_,
            TRUE ~ "autosome")
})

# Per tissue: sex-biased genes tested for GHE, classed as X or autosomal, and whether they are GHE genes
ghe_genes <- map_dfr(intersect(tissue_order, names(GHE_SCE_sbgenes_by_tissue)), function(tiss) {
  x <- GHE_SCE_sbgenes_by_tissue[[tiss]]
  tibble(tissue = tiss,
         gene   = rownames(x$res_GHE),
         chr    = chr_class(x$res_GHE[, "Chromosome"]),
         GHE    = rownames(x$res_GHE) %in% x$GHE_DEGs)
}) %>%
  dplyr::filter(chr %in% c("X", "autosome"))

# Fisher's exact test per tissue (two-sided); odds ratio > 1 = X-linked genes more often GHE than autosomal genes
ghe_x_enrich <- ghe_genes %>%
  group_by(tissue) %>%
  group_modify(function(d, k) {
    tab <- table(factor(d$chr, levels = c("X", "autosome")), factor(d$GHE, levels = c(TRUE, FALSE)))
    ft  <- fisher.test(tab)
    tibble(X_sb_genes          = sum(d$chr == "X"),
           X_GHE               = sum(d$chr == "X" & d$GHE),
           pct_X_GHE           = round(100 * mean(d$GHE[d$chr == "X"]), 1),
           autosomal_sb_genes  = sum(d$chr == "autosome"),
           autosomal_GHE       = sum(d$chr == "autosome" & d$GHE),
           pct_autosomal_GHE   = round(100 * mean(d$GHE[d$chr == "autosome"]), 1),
           odds_ratio          = unname(ft$estimate),
           OR_95CI             = sprintf("%.2f-%.2f", ft$conf.int[1], ft$conf.int[2]),
           p                   = ft$p.value)
  }) %>%
  ungroup() %>%
  mutate(padj = p.adjust(p, method = "BH"),
         tissue = factor(tissue, levels = tissue_order)) %>%
  arrange(tissue)

print(ghe_x_enrich, n = Inf, width = Inf)

# All tissues combined: Cochran-Mantel-Haenszel test (compares X vs autosomal within each tissue, then combines)
cmh_tab <- with(ghe_genes, table(factor(chr, levels = c("X", "autosome")),
                                 factor(GHE, levels = c(TRUE, FALSE)),
                                 tissue))
cmh <- mantelhaen.test(cmh_tab, exact = TRUE)
pooled <- ghe_genes %>% summarise(pct_X_GHE = round(100 * mean(GHE[chr == "X"]), 1),
                                  pct_autosomal_GHE = round(100 * mean(GHE[chr == "autosome"]), 1))
cat(sprintf("All tissues: %.1f%% of X-linked vs %.1f%% of autosomal sex-biased genes were GHE genes; common OR = %.2f (95%% CI %.2f-%.2f), CMH p = %.3g\n",
            pooled$pct_X_GHE, pooled$pct_autosomal_GHE, cmh$estimate, cmh$conf.int[1], cmh$conf.int[2], cmh$p.value))

saveRDS(list(per_tissue = ghe_x_enrich, cmh = cmh, pooled = pooled),
        file.path(base, "R_markdown/GHE_X_vs_autosomal_enrichment.RDS"))

## X-linked vs autosomal enrichment of SCE genes among sex-biased genes
library(dplyr)
library(purrr)
library(tibble)

base <- "/pvol/Manuscript-basis_across_tissues"
GHE_SCE_sbgenes_by_tissue <- readRDS(file.path(base, "R_markdown/GHE_SCE_sbgenes_by_tissue.RDS"))
sex_effect_by_tissue      <- readRDS(file.path(base, "R_markdown/sex_effect_by_tissue.RDS"))
tissue_order <- names(sort(sapply(sex_effect_by_tissue, function(x) length(x$sb_genes)), decreasing = TRUE))

# Chromosome class, same rules as the chromosome-distribution figure
assign("chr_class", function(chr) {
  chr <- as.character(chr)
  case_when(grepl("\\bY\\b", chr) ~ "Y",
            grepl("\\bX\\b", chr) ~ "X",
            is.na(chr) | chr %in% c("", "Un", "MT") ~ NA_character_,
            TRUE ~ "autosome")
})

# Per tissue: sex-biased genes tested for SCE, classed as X or autosomal, and whether they are SCE genes
sce_genes <- map_dfr(intersect(tissue_order, names(GHE_SCE_sbgenes_by_tissue)), function(tiss) {
  x <- GHE_SCE_sbgenes_by_tissue[[tiss]]
  tibble(tissue = tiss,
         gene   = rownames(x$res_SCE),
         chr    = chr_class(x$res_SCE[, "Chromosome"]),
         SCE    = rownames(x$res_SCE) %in% x$SCE_DEGs)
}) %>%
  dplyr::filter(chr %in% c("X", "autosome"))

# Fisher's exact test per tissue (two-sided); odds ratio > 1 = X-linked genes more often SCE than autosomal genes
sce_x_enrich <- sce_genes %>%
  group_by(tissue) %>%
  group_modify(function(d, k) {
    tab <- table(factor(d$chr, levels = c("X", "autosome")), factor(d$SCE, levels = c(TRUE, FALSE)))
    ft  <- fisher.test(tab)
    tibble(X_sb_genes          = sum(d$chr == "X"),
           X_SCE               = sum(d$chr == "X" & d$SCE),
           pct_X_SCE           = round(100 * mean(d$SCE[d$chr == "X"]), 1),
           autosomal_sb_genes  = sum(d$chr == "autosome"),
           autosomal_SCE       = sum(d$chr == "autosome" & d$SCE),
           pct_autosomal_SCE   = round(100 * mean(d$SCE[d$chr == "autosome"]), 1),
           odds_ratio          = unname(ft$estimate),
           OR_95CI             = sprintf("%.2f-%.2f", ft$conf.int[1], ft$conf.int[2]),
           p                   = ft$p.value)
  }) %>%
  ungroup() %>%
  mutate(padj = p.adjust(p, method = "BH"),
         tissue = factor(tissue, levels = tissue_order)) %>%
  arrange(tissue)

print(sce_x_enrich, n = Inf, width = Inf)

# All tissues combined: Cochran-Mantel-Haenszel test (compares X vs autosomal within each tissue, then combines)
cmh_tab <- with(sce_genes, table(factor(chr, levels = c("X", "autosome")),
                                 factor(SCE, levels = c(TRUE, FALSE)),
                                 tissue))
cmh <- mantelhaen.test(cmh_tab, exact = TRUE)
pooled <- sce_genes %>% summarise(pct_X_SCE = round(100 * mean(SCE[chr == "X"]), 1),
                                  pct_autosomal_SCE = round(100 * mean(SCE[chr == "autosome"]), 1))
cat(sprintf("All tissues: %.1f%% of X-linked vs %.1f%% of autosomal sex-biased genes were SCE genes; common OR = %.2f (95%% CI %.2f-%.2f), CMH p = %.3g\n",
            pooled$pct_X_SCE, pooled$pct_autosomal_SCE, cmh$estimate, cmh$conf.int[1], cmh$conf.int[2], cmh$p.value))

saveRDS(list(per_tissue = sce_x_enrich, cmh = cmh, pooled = pooled),
        file.path(base, "R_markdown/SCE_X_vs_autosomal_enrichment.RDS"))

# umber of SCE and GHE across ALL genes, regardless of sex-bias (antagonizing effect)
library(dplyr)
library(purrr)

base <- "/pvol/Manuscript-basis_across_tissues"
ghe_sce_all          <- readRDS(file.path(base, "R_markdown/GHE_SCE_all_genes.RDS"))
sex_effect_by_tissue <- readRDS(file.path(base, "R_markdown/sex_effect_by_tissue.RDS"))

tissue_order_fig <- names(sort(sapply(sex_effect_by_tissue, function(x) length(x$sb_genes)), decreasing = TRUE))

g     <- ghe_sce_all$genes
gcols <- names(g)

# Find a unique column whose name matches all patterns and none of the excluded ones
assign("pick_col", function(cols, include, exclude = NULL) {
  hit <- Reduce(`&`, lapply(include, function(p) grepl(p, cols, ignore.case = TRUE)))
  if (!is.null(exclude)) hit <- hit & !grepl(exclude, cols, ignore.case = TRUE)
  if (sum(hit) != 1) stop("Could not find a unique column for: ", paste(include, collapse = " + "),
                          "\nColumns are: ", paste(cols, collapse = ", "))
  cols[hit]
})
g_tissue   <- pick_col(gcols, "tissue")
g_ghe_padj <- pick_col(gcols, c("GHE", "padj|fdr|adj"))
g_sce_padj <- pick_col(gcols, c("SCE", "padj|fdr|adj"))

# GHE and SCE genes (FDR < 0.05) among all genes tested per tissue
deg_counts <- map_dfr(tissue_order_fig, function(tiss) {
  d <- g[g[[g_tissue]] == tiss, ]
  n <- nrow(d)
  tibble(tissue = if (exists("tissue_label")) tissue_label(tiss) else tiss,
         tested = n,
         GHE    = sum(d[[g_ghe_padj]] < 0.05, na.rm = TRUE),
         SCE    = sum(d[[g_sce_padj]] < 0.05, na.rm = TRUE)) %>%
    mutate(GHE_pct = round(100 * GHE / tested, 1),
           SCE_pct = round(100 * SCE / tested, 1))
})

cat(sprintf("%s: %s genes tested; GHE %s (%.1f%%); SCE %s (%.1f%%)\n",
            deg_counts$tissue,
            format(deg_counts$tested, big.mark = ","),
            format(deg_counts$GHE, big.mark = ","), deg_counts$GHE_pct,
            format(deg_counts$SCE, big.mark = ","), deg_counts$SCE_pct), sep = "")

## Supp. tables 3 & 4: GHE vs SCE on sex-biased genes: effect sizes, correlations with the sex effect and Steiger tests (rat and mouse) ####
library(dplyr)
library(purrr)
library(psych)
library(AnnotationDbi)
library(org.Mm.eg.db)
library(writexl)

base <- "/pvol/Manuscript-basis_across_tissues"

sex_effect_by_tissue      <- readRDS(file.path(base, "R_markdown/sex_effect_by_tissue.RDS"))
GHE_SCE_sbgenes_by_tissue <- readRDS(file.path(base, "R_markdown/GHE_SCE_sbgenes_by_tissue.RDS"))
mouse_results             <- readRDS(file.path(base, "FCG_mouse_results_by_tissue.RDS"))

assign("is_autosomal", function(chr) !is.na(chr) & chr != "" & !grepl("\\bX\\b|\\bY\\b|MT|Un", chr))

# Correlations of the sex effect with GHE and with SCE across sex-biased genes, all and autosomal genes;
# Steiger's test (psych::r.test, r12 = GHE, r13 = SCE: positive t = r_GHE > r_SCE);
# BH across tissues, separately for all genes and autosomal genes; tissues ordered by number of sex-biased genes
assign("es_correlations", function(es_by_tissue, tissue_order) {
  map_dfr(tissue_order, function(tiss) {
    d <- es_by_tissue[[tiss]]
    map_dfr(c("all genes", "autosomal genes"), function(set) {
      dd <- if (set == "autosomal genes") dplyr::filter(d, is_autosomal(Chromosome)) else d
      dd <- dplyr::filter(dd, !is.na(SB_lfc), !is.na(GHE_lfc), !is.na(SCE_lfc))
      ct_g <- cor.test(dd$SB_lfc, dd$GHE_lfc)
      ct_s <- cor.test(dd$SB_lfc, dd$SCE_lfc)
      r_gs <- cor(dd$GHE_lfc, dd$SCE_lfc)
      rt   <- psych::r.test(n = nrow(dd), r12 = unname(ct_g$estimate), r13 = unname(ct_s$estimate), r23 = r_gs)
      tibble(tissue = tiss, gene_set = set, n_genes = nrow(dd),
             r_GHE = unname(ct_g$estimate), p_GHE = ct_g$p.value,
             r_SCE = unname(ct_s$estimate), p_SCE = ct_s$p.value,
             r_GHE_SCE = r_gs, steiger_t = unname(rt$t), steiger_p = unname(rt$p))
    })
  }) %>%
    group_by(gene_set) %>%
    mutate(padj_GHE = p.adjust(p_GHE, method = "BH"), padj_SCE = p.adjust(p_SCE, method = "BH"),
           steiger_padj = p.adjust(steiger_p, method = "BH")) %>%
    ungroup() %>%
    dplyr::select(tissue, gene_set, n_genes, r_GHE, p_GHE, padj_GHE, r_SCE, p_SCE, padj_SCE,
                  r_GHE_SCE, steiger_t, steiger_p, steiger_padj)
})

# README in the same layout as the rat table; species-specific title, description, genes and effects text
assign("es_readme", function(title, description, genes, effects) {
  data.frame(Item = c(
    "Title", "Description", "Genes", "Effects", "Effect direction", "Correlations", "Autosomal genes",
    "GHE vs SCE", "Multiple testing", "Note on p-values", "",
    "COLUMNS: correlations",
    "tissue", "gene_set", "n_genes", "r_GHE", "p_GHE", "padj_GHE", "r_SCE", "p_SCE", "padj_SCE",
    "r_GHE_SCE", "steiger_t", "steiger_p", "steiger_padj"
  ), Description = c(
    title, description, genes, effects,
    "Positive values = higher in males, with testes, or with XY chromosomes.",
    "Pearson correlation of the sex effect with the GHE and with the SCE effect, across sex-biased genes.",
    "Genes on autosomes only (excluding X, Y, mitochondrial and unplaced genes), to remove the influence of sex-chromosome genes with very large effects.",
    "Steiger's test for two dependent correlations sharing the sex effect (psych::r.test): is the sex effect more strongly correlated with GHE or with SCE?",
    "Benjamini-Hochberg adjusted p-values across tissues, separately for all genes and autosomal genes.",
    "Wild-type animals contribute to both the sex-effect and the GHE/SCE models, so the sex effect and each of GHE and SCE are not independent, and p-values for correlations against zero are inflated. The comparison of GHE with SCE (Steiger's test) is less affected, because both correlations share the same dependence on the sex effect.",
    "", "",
    "Tissue analysed.",
    "all genes or autosomal genes.",
    "Number of sex-biased genes with sex, GHE and SCE estimates.",
    "Pearson correlation of the sex effect with the GHE.",
    "P-value for r_GHE (see note on p-values).",
    "BH-adjusted p-value for r_GHE.",
    "Pearson correlation of the sex effect with the SCE.",
    "P-value for r_SCE (see note on p-values).",
    "BH-adjusted p-value for r_SCE.",
    "Pearson correlation between the GHE and SCE effects (used in Steiger's test).",
    "Steiger's t statistic (positive: r_GHE > r_SCE; negative: r_SCE > r_GHE).",
    "Steiger's test p-value.",
    "BH-adjusted Steiger p-value."
  ))
})

# Rat: sex effect (wild-type XY males vs XX females) and GHE/SCE log2FC for the sex-biased genes
rat_order <- names(sort(sapply(sex_effect_by_tissue, function(x) length(x$sb_genes)), decreasing = TRUE))
es_matrix_by_tissue <- lapply(setNames(rat_order, rat_order), function(tiss) {
  sb  <- sex_effect_by_tissue[[tiss]]
  ref <- GHE_SCE_sbgenes_by_tissue[[tiss]]
  g   <- intersect(sb$sb_genes, rownames(ref$res_GHE))
  tibble(gene       = g,
         Chromosome = as.character(ref$res_GHE[g, "Chromosome"]),
         SB_lfc     = sb$res_wt[g, "log2FoldChange"],
         GHE_lfc    = ref$res_GHE[g, "log2FoldChange"],
         SCE_lfc    = ref$res_SCE[g, "log2FoldChange"])
})
rat_es_stats <- es_correlations(es_matrix_by_tissue, rat_order)
print(rat_es_stats, n = Inf, width = Inf)

saveRDS(es_matrix_by_tissue, file.path(base, "R_markdown/es_matrix_by_tissue.RDS"))
saveRDS(rat_es_stats,        file.path(base, "R_markdown/rat_sb_GHE_SCE_cor.RDS"))

write_xlsx(list(
  README = es_readme(
    "Supplementary Table SX. Correlation of the rat sex effect with gonadal hormone (GHE) and sex chromosome (SCE) effects among sex-biased genes",
    "For rat sex-biased genes in each tissue, the sex effect (log2 fold change, XY males vs XX females) was correlated with the GHE and SCE effects of the same genes.",
    "Sex-biased genes (FDR < 0.05, wild-type XX females vs XY males) tested in the GHE/SCE model of each tissue.",
    "GHE: log2 fold change testes vs ovaries; SCE: log2 fold change XY vs XX; both from the DESeq2 model ~ generation + batch + gonads + chromosomes (covariates where they vary)."),
  correlations = rat_es_stats),
  file.path(base, "SUPP_material/TableSX_rat_sb_GHE_SCE_correlations.xlsx"))

# Mouse: same, from the FCG mouse results (same pipeline as rat)
mouse_order <- names(sort(sapply(mouse_results, function(x) length(x[[1]]$sb_genes)), decreasing = TRUE))
mouse_es_by_tissue <- lapply(setNames(mouse_order, mouse_order), function(tiss) {
  x   <- mouse_results[[tiss]][[grep("^dds", names(mouse_results[[tiss]]), value = TRUE)]]
  sb  <- x$sex_effect$sex  %>% dplyr::filter(gene %in% x$sb_genes) %>% dplyr::select(gene, SB_lfc = log2FoldChange)
  ghe <- x$main_SCE_GHE$GHE %>% dplyr::select(gene, GHE_lfc = log2FoldChange)
  sce <- x$main_SCE_GHE$SCE %>% dplyr::select(gene, SCE_lfc = log2FoldChange)
  d   <- sb %>% inner_join(ghe, by = "gene") %>% inner_join(sce, by = "gene")
  chr <- suppressWarnings(suppressMessages(mapIds(org.Mm.eg.db, keys = unique(d$gene), keytype = "SYMBOL",
                                                  column = "CHR", multiVals = "first")))
  d %>% mutate(Chromosome = unname(chr[gene]), .after = gene)
})
mouse_es_stats <- es_correlations(mouse_es_by_tissue, mouse_order)
print(mouse_es_stats, n = Inf, width = Inf)

saveRDS(mouse_es_by_tissue, file.path(base, "R_markdown/mouse_es_matrix_by_tissue.RDS"))
saveRDS(mouse_es_stats,     file.path(base, "R_markdown/mouse_sb_GHE_SCE_cor.RDS"))

write_xlsx(list(
  README = es_readme(
    "Supplementary Table SX. Correlation of the mouse sex effect with gonadal hormone (GHE) and sex chromosome (SCE) effects among sex-biased genes",
    "For mouse (four core genotypes) sex-biased genes in each tissue, the sex effect (log2 fold change, XY males vs XX females) was correlated with the GHE and SCE effects of the same genes. Data: lung GSE162853, hippocampus GSE184098, liver GSE202977, spleen GSE244866, reanalysed with the same DESeq2 pipeline as the rat data.",
    "Sex-biased genes (FDR < 0.05, XX females with ovaries vs XY males with testes) tested in the GHE/SCE model of each tissue.",
    "GHE: log2 fold change testes vs ovaries; SCE: log2 fold change XY vs XX; both from the DESeq2 model ~ covariates + gonads + chromosomes (covariates where they vary: lung, condition; liver, treatment)."),
  correlations = mouse_es_stats),
  file.path(base, "SUPP_material/TableSX_mouse_sb_GHE_SCE_correlations.xlsx"))

## Supp. table 7: JASPAR motif enrichment (all motifs, SCE and GHE) ####
library(dplyr)
library(writexl)

base <- "/pvol/Manuscript-basis_across_tissues"

enrichment_results <- readRDS(file.path(base, "R_markdown/jaspar_enrichment_results.RDS"))
motif_family_raw   <- readRDS(file.path(base, "R_markdown/jaspar_family_lookup.RDS"))

family_map <- motif_family_raw %>%
  dplyr::distinct(motif, .keep_all = TRUE) %>%
  dplyr::select(motif, jaspar_id = id, family)

motif_table <- bind_rows(enrichment_results$sce_enrichment %>% mutate(geneset = "SCE"),
                         enrichment_results$ghe_enrichment %>% mutate(geneset = "GHE")) %>%
  left_join(family_map, by = "motif") %>%
  mutate(pct_foreground_with_motif = round(100 * fg_with_motif / n_foreground, 1),
         pct_background_with_motif = round(100 * bg_with_motif / n_background, 1),
         direction = ifelse(odds_ratio > 1, "enriched", "depleted"),
         significant = padj < 0.05) %>%
  dplyr::select(geneset, tissue, motif, jaspar_id, family, n_foreground, n_background,
                fg_with_motif, bg_with_motif, pct_foreground_with_motif, pct_background_with_motif,
                odds_ratio, pvalue, padj, direction, significant) %>%
  arrange(geneset, tissue, padj)

motif_summary <- motif_table %>%
  group_by(geneset, tissue) %>%
  summarise(n_foreground_genes = dplyr::first(n_foreground),
            n_background_genes = dplyr::first(n_background),
            motifs_tested      = n(),
            sig_enriched       = sum(significant & direction == "enriched", na.rm = TRUE),
            sig_depleted       = sum(significant & direction == "depleted", na.rm = TRUE),
            .groups = "drop")

hormone_receptors <- motif_table %>%
  dplyr::filter(grepl("steroid hormone|NR3", family, ignore.case = TRUE)) %>%
  arrange(padj)

readme <- data.frame(Item = c(
  "Title",
  "Description",
  "Promoters",
  "Motifs",
  "Motif matching",
  "Test",
  "Background",
  "Multiple testing",
  "TF families",
  "",
  "SHEETS",
  "summary",
  "SCE_all_motifs",
  "GHE_all_motifs",
  "hormone_receptors",
  "",
  "COLUMNS: summary",
  "geneset", "tissue", "n_foreground_genes", "n_background_genes", "motifs_tested", "sig_enriched", "sig_depleted",
  "",
  "COLUMNS: motif sheets",
  "geneset", "tissue", "motif", "jaspar_id", "family", "n_foreground", "n_background",
  "fg_with_motif", "bg_with_motif", "pct_foreground_with_motif", "pct_background_with_motif",
  "odds_ratio", "pvalue", "padj", "direction", "significant"
), Description = c(
  "Supplementary Table SX. Transcription factor motif enrichment in promoters of SCE and GHE genes",
  "Enrichment of JASPAR transcription factor binding motifs in the promoters of genes with a sex chromosome effect (SCE) or gonadal hormone effect (GHE), tested separately in each rat tissue.",
  "Promoter windows of -1,000 to +100 bp around the transcription start site of each gene (rat GRCr8, RefSeq annotation).",
  "JASPAR 2026 CORE vertebrates non-redundant position frequency matrices.",
  "Motif occurrences in promoter sequences identified with motifmatchr (default settings).",
  "Fisher's exact test per motif: promoters of SCE (or GHE) genes vs promoters of background genes, with or without the motif.",
  "All other genes tested in the same tissue's GHE/SCE DESeq2 model (genes passing expression filtering), excluding the SCE (or GHE) genes themselves.",
  "Benjamini-Hochberg adjusted p-values, computed separately for each tissue and gene set.",
  "TF family of each motif from the JASPAR database (REST API).",
  "",
  "",
  "Per tissue and gene set: number of foreground and background genes, motifs tested, and motifs significantly enriched or depleted (FDR < 0.05).",
  "All motifs tested for SCE genes, all tissues, ordered by FDR within tissue.",
  "All motifs tested for GHE genes, all tissues, ordered by FDR within tissue.",
  "Steroid hormone receptor (NR3) motifs only, including androgen (Ar), oestrogen (ESR1, ESR2) and progesterone (PGR/Pgr) receptors, both gene sets.",
  "",
  "",
  "SCE or GHE gene set.",
  "Tissue analysed.",
  "Number of SCE (or GHE) genes with a promoter sequence.",
  "Number of background genes with a promoter sequence.",
  "Number of motifs tested.",
  "Number of motifs significantly enriched (FDR < 0.05, odds ratio > 1).",
  "Number of motifs significantly depleted (FDR < 0.05, odds ratio < 1).",
  "",
  "",
  "SCE or GHE gene set.",
  "Tissue analysed.",
  "Motif (transcription factor) name as given in JASPAR.",
  "JASPAR matrix ID.",
  "JASPAR transcription factor family.",
  "Number of SCE (or GHE) genes with a promoter sequence.",
  "Number of background genes with a promoter sequence.",
  "Number of SCE (or GHE) gene promoters containing the motif.",
  "Number of background gene promoters containing the motif.",
  "Percentage of SCE (or GHE) gene promoters containing the motif.",
  "Percentage of background gene promoters containing the motif.",
  "Odds ratio from Fisher's exact test (> 1: more frequent in SCE/GHE gene promoters).",
  "Fisher's exact test p-value.",
  "Benjamini-Hochberg adjusted p-value (within tissue and gene set).",
  "enriched (odds ratio > 1) or depleted (odds ratio < 1).",
  "TRUE if padj < 0.05."
))

write_xlsx(list(README            = readme,
                summary           = motif_summary,
                SCE_all_motifs    = motif_table %>% dplyr::filter(geneset == "SCE"),
                GHE_all_motifs    = motif_table %>% dplyr::filter(geneset == "GHE"),
                hormone_receptors = hormone_receptors),
           file.path(base, "SUPP_material/TableSX_JASPAR_motif_enrichment.xlsx"))

motif_summary

#how many total rats per geno
library(dplyr)

base  <- "/pvol/Manuscript-basis_across_tissues"
pheno <- as.data.frame(readRDS(file.path(base, "FILES_FINAL/pheno_final.RDS")))

# Check column names (sample ID, chromosomes, gonads) before counting
print(names(pheno))

samples <- if ("sample" %in% names(pheno)) as.character(pheno$sample) else rownames(pheno)

rats <- tibble(sample      = samples,
               rat_id      = sub("^[^_]+_([0-9]+)_.*$", "\\1", samples),   # number between the first two underscores
               chromosomes = as.character(pheno$chromosomes),
               gonads      = as.character(pheno$gonads)) %>%
  mutate(group = paste(chromosomes, ifelse(gonads == "T", "males", "females")))

cat("Samples:", nrow(rats), "\n")
cat("Unique rats:", n_distinct(rats$rat_id), "\n\n")

# Any rat ID recorded with more than one genotype across its tissues (should be none)
conflicts <- rats %>% group_by(rat_id) %>% filter(n_distinct(group) > 1) %>% arrange(rat_id)
if (nrow(conflicts)) { cat("Rat IDs with conflicting genotypes:\n"); print(conflicts, n = Inf) } else cat("No genotype conflicts\n\n")

# Unique rats per genotype group
rats %>%
  distinct(rat_id, group) %>%
  count(group, name = "rats") %>%
  arrange(factor(group, levels = c("XX females", "XY females", "XO females", "XXY females",
                                   "XX males", "XY males", "XYY males"))) %>%
  print()

#number of rats per generation
library(dplyr)
library(tidyr)

base  <- "/pvol/Manuscript-basis_across_tissues"
pheno <- as.data.frame(readRDS(file.path(base, "FILES_FINAL/pheno_final.RDS")))

# Check column names (sample ID, chromosomes, gonads, generation) before counting
print(names(pheno))

samples <- if ("sample" %in% names(pheno)) as.character(pheno$sample) else rownames(pheno)

group_levels <- c("XX females", "XY females", "XO females", "XXY females", "XX males", "XY males", "XYY males")

rats <- tibble(sample      = samples,
               rat_id      = sub("^[^_]+_([0-9]+)_.*$", "\\1", samples),   # number between the first two underscores
               chromosomes = as.character(pheno$chromosomes),
               gonads      = as.character(pheno$gonads),
               generation  = as.character(pheno$generation)) %>%
  mutate(group = paste(chromosomes, ifelse(gonads == "T", "males", "females")))

cat("Samples:", nrow(rats), "\n")
cat("Unique rats:", n_distinct(rats$rat_id), "\n\n")

# Any rat ID recorded with more than one genotype or generation across its tissues (should be none)
conflicts <- rats %>% group_by(rat_id) %>%
  filter(n_distinct(group) > 1 | n_distinct(generation) > 1) %>% arrange(rat_id)
if (nrow(conflicts)) { cat("Rat IDs with conflicting genotype or generation:\n"); print(conflicts, n = Inf) } else cat("No genotype or generation conflicts\n\n")

# Unique rats per genotype group
rats %>%
  distinct(rat_id, group) %>%
  count(group, name = "rats") %>%
  arrange(factor(group, levels = group_levels)) %>%
  print()

# Unique rats per generation
cat("\nUnique rats per generation:\n")
rats %>%
  distinct(rat_id, generation) %>%
  count(generation, name = "rats") %>%
  print()

# Unique rats per generation and genotype group
cat("\nUnique rats per generation and genotype group:\n")
rats %>%
  distinct(rat_id, generation, group) %>%
  count(generation, group) %>%
  mutate(group = factor(group, levels = group_levels)) %>%
  pivot_wider(names_from = group, values_from = n, values_fill = 0, names_sort = TRUE) %>%
  print(width = Inf)

##Supp. table 5: human sex effect vs rodent GHE/SCE correlations, and GHE-vs-SCE Steiger tests####
library(dplyr)
library(writexl)

base <- "/pvol/Manuscript-basis_across_tissues"
res  <- readRDS(file.path(base, "R_markdown/human_sb_rodent_GHE_SCE_cor.RDS"))

disp_name <- function(t) dplyr::recode(t, "substantia nigra" = "SN", "pfc" = "PFC")

# padj_all and padj_auto as saved (BH within GHE/SCE rows and within sex effect rows separately, as in the figures);
# Spearman p-values adjusted the same way
cor_table <- res$cor %>%
  mutate(tissue = disp_name(tissue),
         family = ifelse(effect == "sex effect", "sex effect", "GHE/SCE")) %>%
  group_by(family) %>%
  mutate(padj_rho_auto = p.adjust(p_rho_auto, method = "BH")) %>%
  ungroup() %>%
  dplyr::select(tissue, species, effect, n_all, r_all, p_all, padj_all,
                n_auto, r_auto, p_auto, padj_auto, rho_auto, p_rho_auto, padj_rho_auto)

steiger_table <- res$steiger %>%
  mutate(tissue = disp_name(tissue)) %>%
  dplyr::select(tissue, species, n_auto, r_SCE, r_GHE, steiger_t, steiger_p, steiger_padj)

readme <- data.frame(Item = c(
  "Title",
  "Description",
  "Human sex-biased genes",
  "Rodent effects",
  "Orthologs",
  "Effect direction",
  "Correlations",
  "Autosomal genes",
  "GHE vs SCE comparison",
  "Multiple testing",
  "",
  "SHEETS",
  "correlations",
  "GHE_vs_SCE_steiger",
  "",
  "COLUMNS: correlations",
  "tissue", "species", "effect", "n_all", "r_all", "p_all", "padj_all",
  "n_auto", "r_auto", "p_auto", "padj_auto", "rho_auto", "p_rho_auto", "padj_rho_auto",
  "",
  "COLUMNS: GHE_vs_SCE_steiger",
  "tissue", "species", "n_auto", "r_SCE", "r_GHE", "steiger_t", "steiger_p", "steiger_padj"
), Description = c(
  "Supplementary Table SX. Correlation of human sex differences with rodent sex, gonadal hormone (GHE) and sex chromosome (SCE) effects",
  "For human sex-biased genes in each tissue, the human sex difference was correlated with the sex effect, GHE and SCE of their rat and mouse orthologs in the same tissue.",
  "Genes differentially expressed between men and women in GTEx v11 (FDR < 0.05), per tissue.",
  "Rat and mouse: log2 fold changes for all tested genes from DESeq2, per tissue. Sex effect: wild-type-like XX females with ovaries vs XY males with testes. GHE and SCE: model with gonad type (testes vs ovaries) and sex chromosome complement (XY vs XX), using XX and XY animals with ovaries or testes.",
  "One-to-one orthologs only (each human gene mapping to exactly one rodent gene and vice versa).",
  "Positive values = higher in men (human), in XY males (rodent sex effect), with testes (GHE) or with XY chromosomes (SCE).",
  "Pearson correlation between the human log2 fold change and the rodent log2 fold change, across human sex-biased genes with an ortholog value; Spearman correlation as a robustness check.",
  "Genes on human autosomes only (excluding X, Y and mitochondrial genes), to remove the influence of conserved sex-chromosome genes with very large effects.",
  "Steiger's test for two dependent correlations sharing the human sex effect (psych::r.test), comparing the SCE and GHE correlations within each tissue and rodent, autosomal genes only.",
  "Benjamini-Hochberg adjusted p-values across all tissues and species, within each column, separately for the GHE/SCE rows and the sex effect rows; Steiger p-values adjusted across all tissues and species.",
  "",
  "",
  "Correlations per tissue, rodent species and effect, for all genes and for autosomal genes.",
  "Comparison of SCE vs GHE correlations (autosomal genes) per tissue and rodent species.",
  "",
  "",
  "Tissue analysed.",
  "Rodent species (rat or mouse).",
  "Rodent effect: sex effect (XY males vs XX females), GHE (gonadal hormone effect) or SCE (sex chromosome effect).",
  "Number of human sex-biased genes with a rodent ortholog value (all chromosomes).",
  "Pearson correlation, all genes.",
  "P-value for r_all.",
  "BH-adjusted p-value for r_all.",
  "Number of autosomal human sex-biased genes with a rodent ortholog value.",
  "Pearson correlation, autosomal genes only.",
  "P-value for r_auto.",
  "BH-adjusted p-value for r_auto.",
  "Spearman correlation, autosomal genes only.",
  "P-value for rho_auto.",
  "BH-adjusted p-value for rho_auto.",
  "",
  "",
  "Tissue analysed.",
  "Rodent species (rat or mouse).",
  "Number of autosomal human sex-biased genes with both GHE and SCE values for that rodent.",
  "Pearson correlation of the human sex effect with the rodent SCE (autosomal genes).",
  "Pearson correlation of the human sex effect with the rodent GHE (autosomal genes).",
  "Steiger's t statistic (positive: r_SCE > r_GHE; negative: r_GHE > r_SCE).",
  "Steiger's test p-value.",
  "BH-adjusted Steiger p-value."
))

write_xlsx(list(README = readme, correlations = cor_table, GHE_vs_SCE_steiger = steiger_table),
           file.path(base, "SUPP_material/TableSX_human_rodent_GHE_SCE_correlations.xlsx"))

#check Rpl17 sig across human and mouse tissue - nope, rat only
library(dplyr)
library(purrr)
library(AnnotationDbi)
library(org.Hs.eg.db)

base <- "/pvol/Manuscript-basis_across_tissues"
gtex_v11_sex_res_full <- readRDS(file.path(base, "gtex_v11_sex_res_full.RDS"))
FCG_MOUSE_lm_stats    <- readRDS(file.path(base, "FCG_mouse_four_tissues_lm_stats.RDS"))
sex_effect_by_tissue  <- readRDS(file.path(base, "R_markdown/sex_effect_by_tissue.RDS"))

lfc_of <- function(tb) if ("log2FoldChange" %in% names(tb)) tb$log2FoldChange else tb$log2FC
rpl17_entrez <- unname(mapIds(org.Hs.eg.db, keys = "RPL17", keytype = "SYMBOL", column = "ENTREZID"))

# Human (GTEx): gene column may be symbols or Entrez IDs
human <- map_dfr(names(gtex_v11_sex_res_full), function(tiss) {
  tb <- as.data.frame(gtex_v11_sex_res_full[[tiss]])
  i  <- which(toupper(tb$gene) == "RPL17" | tb$gene == rpl17_entrez)
  if (!length(i)) return(tibble(species = "human", tissue = tiss, log2FC = NA, padj = NA))
  tibble(species = "human", tissue = tiss, log2FC = lfc_of(tb)[i[1]], padj = tb$padj[i[1]])
})

# Mouse (FCG, WT sex comparison)
mouse <- map_dfr(names(FCG_MOUSE_lm_stats), function(tiss) {
  nm <- grep("^dds", names(FCG_MOUSE_lm_stats[[tiss]]), value = TRUE)
  tb <- as.data.frame(FCG_MOUSE_lm_stats[[tiss]][[nm]][["sex_effect"]][["sex"]])
  i  <- which(tb$gene == "Rpl17")
  if (!length(i)) return(tibble(species = "mouse", tissue = tiss, log2FC = NA, padj = NA))
  tibble(species = "mouse", tissue = tiss, log2FC = lfc_of(tb)[i[1]], padj = tb$padj[i[1]])
})

# Rat (WT XY males vs XX females), for reference
rat <- map_dfr(names(sex_effect_by_tissue), function(tiss) {
  res <- as.data.frame(sex_effect_by_tissue[[tiss]]$res_wt)
  if (!"Rpl17" %in% rownames(res)) return(tibble(species = "rat", tissue = tiss, log2FC = NA, padj = NA))
  tibble(species = "rat", tissue = tiss, log2FC = res["Rpl17", "log2FoldChange"], padj = res["Rpl17", "padj"])
})

bind_rows(rat, mouse, human) %>%
  mutate(DEG = !is.na(padj) & padj < 0.05) %>%
  print(n = Inf)

## Supp. Sensitivity analyses for the X and Y dosage model ####
# 1) model fitted within ovaries and within testes separately (gonad term dropped)
# 2) model fitted after excluding all animals with no Y chromosome (XO and XX, both gonads)
# Effect sizes at the original X and Y dosage DEGs are saved for the supplementary figure
library(DESeq2)
library(dplyr)
library(tibble)

base <- "/pvol/Manuscript-basis_across_tissues"
XY_dosage_sbSCE_by_tissue <- readRDS(file.path(base, "R_markdown/XY_dosage_sbSCE_by_tissue.RDS"))

gonad_var <- "gonads"   # O = ovaries, T = testes
x_coef    <- "numbX"    # X dosage coefficient name
y_coef    <- "numbY"    # Y dosage coefficient name
# coefficient name from a DESeq2 results description, e.g. "log2 fold change (MLE): X_dosage"
assign("coef_from_res", function(res, dds) {
  d <- try(as.character(mcols(res)$description), silent = TRUE)
  if (inherits(d, "try-error")) return(NA_character_)
  d <- d[grepl("^log2 fold change", d)]
  if (length(d) == 0) return(NA_character_)
  lab <- sub(".*: ", "", d[1])
  hit <- resultsNames(dds)[resultsNames(dds) == lab | gsub("_", " ", resultsNames(dds)) == lab]
  if (length(hit) == 1) hit else NA_character_
})

first <- XY_dosage_sbSCE_by_tissue[[1]]
if (is.null(x_coef)) x_coef <- coef_from_res(first$res_X, first$dds)
if (is.null(y_coef)) y_coef <- coef_from_res(first$res_Y, first$dds)
message("Original design: ", paste(deparse(design(first$dds)), collapse = ""))
message("Coefficients: ", paste(resultsNames(first$dds), collapse = ", "))
message("Using X coefficient '", x_coef, "' and Y coefficient '", y_coef, "'")
if (is.na(x_coef) || is.na(y_coef) || !all(c(x_coef, y_coef) %in% resultsNames(first$dds)))
  stop("Set x_coef and y_coef by hand to the X and Y dosage names listed in resultsNames() above")
if (!all(c(x_coef, y_coef) %in% colnames(colData(first$dds))) ||
    !is.numeric(colData(first$dds)[[x_coef]]) || !is.numeric(colData(first$dds)[[y_coef]]))
  stop("X and Y dosage are expected as numeric colData columns with the same names as their coefficients")

# Refit the original design on a subset of animals: same terms, minus any term that is dropped
# on purpose (gonads) or no longer varies in the subset (e.g. a batch with one level left)
assign("fit_subset", function(dds, keep, drop_vars = character(0)) {
  cd <- droplevels(as.data.frame(colData(dds))[keep, , drop = FALSE])
  tl <- attr(terms(design(dds)), "term.labels")
  ok <- vapply(tl, function(tm) {
    v <- all.vars(stats::reformulate(tm))
    !any(v %in% drop_vars) && all(vapply(v, function(vv) length(unique(cd[[vv]])) > 1, logical(1)))
  }, logical(1))
  if (!all(c(x_coef, y_coef) %in% tl[ok])) stop("X or Y dosage does not vary in this subset")
  f  <- stats::reformulate(tl[ok])
  mm <- model.matrix(f, cd)
  if (qr(mm)$rank < ncol(mm)) stop("design not full rank (confounded terms): ", paste(deparse(f), collapse = ""))
  d <- DESeqDataSetFromMatrix(counts(dds)[, keep], colData = cd, design = f)
  d <- DESeq(d, quiet = TRUE)
  list(formula = paste(deparse(f), collapse = ""), dropped_terms = tl[!ok],
       groups = table(paste0(cd$chromosomes, "_", cd[[gonad_var]])),
       X = results(d, name = x_coef), Y = results(d, name = y_coef))
})

analyses <- c("Ovaries only", "Testes only", "Excluding XO and XX")

sens_effects <- list()
sens_models  <- list()
for (tiss in names(XY_dosage_sbSCE_by_tissue)) {
  x     <- XY_dosage_sbSCE_by_tissue[[tiss]]
  dds   <- x$dds
  cd    <- as.data.frame(colData(dds))
  genes <- list("X dosage" = x$X_DEGs, "Y dosage" = x$Y_DEGs)
  if (length(unlist(genes)) == 0) { message(tiss, ": no X or Y dosage DEGs, skipped"); next }
  
  # Original effect sizes recomputed from the saved fitted model (unshrunk, same as the refits)
  orig <- list("X dosage" = results(dds, name = x_coef), "Y dosage" = results(dds, name = y_coef))
  
  for (an in analyses) {
    # Animals kept and terms dropped for each analysis
    if (an == "Ovaries only") {
      keep <- cd[[gonad_var]] == "O"; drop <- gonad_var
    } else if (an == "Testes only") {
      keep <- cd[[gonad_var]] == "T"; drop <- gonad_var
    } else {
      keep <- cd[[y_coef]] > 0;       drop <- character(0)
    }
    
    fit <- try(fit_subset(dds, keep, drop), silent = TRUE)
    if (inherits(fit, "try-error")) {
      message(tiss, " / ", an, ": NOT FITTED - ", conditionMessage(attr(fit, "condition")))
      next
    }
    message(tiss, " / ", an, ": ", fit$formula, " | ", paste(names(fit$groups), fit$groups, sep = "=", collapse = " "))
    
    sens_models[[length(sens_models) + 1]] <- tibble(
      tissue = tiss, analysis = an, formula = fit$formula,
      dropped_terms = paste(fit$dropped_terms, collapse = ", "),
      groups = paste(names(fit$groups), fit$groups, sep = " = ", collapse = "; "))
    
    new <- list("X dosage" = fit$X, "Y dosage" = fit$Y)
    for (ef in names(genes)) {
      g <- intersect(genes[[ef]], rownames(dds))
      if (length(g) == 0) next
      sens_effects[[length(sens_effects) + 1]] <- tibble(
        tissue = tiss, analysis = an, effect = ef, gene = g,
        lfc_orig  = orig[[ef]][g, "log2FoldChange"],
        lfc_new   = new[[ef]][g, "log2FoldChange"],
        lfcSE_new = new[[ef]][g, "lfcSE"],
        padj_new  = new[[ef]][g, "padj"])
    }
  }
}

sens_effects <- bind_rows(sens_effects)
sens_models  <- bind_rows(sens_models)
print(sens_models, n = Inf, width = Inf)
dplyr::count(sens_effects, analysis, tissue, effect)

saveRDS(list(effects = sens_effects, models = sens_models, x_coef = x_coef, y_coef = y_coef),
        file.path(base, "R_markdown/XY_dosage_sensitivity.RDS"))

## Supp. table: Reactome ORA background sens. analysis ####
library(dplyr)
library(openxlsx)

base     <- "/pvol/Manuscript-basis_across_tissues"
out_file <- file.path(base, "SUPP_material/TableSX_Reactome_ORA.xlsx")
fdr      <- 0.05

reactome_results     <- as.data.frame(readRDS(file.path(base, "R_markdown/reactome_results_all.RDS")))
pathway_comparison   <- as.data.frame(readRDS(file.path(base, "R_markdown/reactome_background_comparison.RDS")))
sex_effect_by_tissue <- readRDS(file.path(base, "R_markdown/sex_effect_by_tissue.RDS"))

# Tissue order: by number of sex-biased genes, largest first (same as the figures)
tissue_order <- names(sort(sapply(sex_effect_by_tissue, function(x) length(x$sb_genes)), decreasing = TRUE))
effect_order <- c("GHE", "SCE", setdiff(sort(unique(reactome_results$effect)), c("GHE", "SCE")))

assign("order_rows", function(d) {
  d %>%
    mutate(effect = factor(effect, levels = effect_order),
           tissue = factor(tissue, levels = c(intersect(tissue_order, unique(tissue)), setdiff(unique(tissue), tissue_order))))
})

# Main results: identifiers first, statistics, then genes; any other columns kept at the end
front <- c("effect", "tissue", "ID", "Description", "GeneRatio", "BgRatio", "RichFactor", "FoldEnrichment",
           "zScore", "pvalue", "p.adjust", "qvalue", "Count", "geneID")
cols  <- c(intersect(front, names(reactome_results)), setdiff(names(reactome_results), front))

all_res <- reactome_results[, cols] %>%
  order_rows() %>%
  arrange(effect, tissue, p.adjust) %>%
  mutate(effect = as.character(effect), tissue = as.character(tissue))

sig_res <- all_res %>% dplyr::filter(!is.na(p.adjust), p.adjust < fdr)

# Background comparison: significant pathways (FDR < 0.05, at least 2 genes) with each background
comp_cols <- c("effect", "tissue", "ID", "Description", "found_in", "padj_all", "genes_all", "padj_sb", "genes_sb")
comp_res  <- pathway_comparison[, intersect(comp_cols, names(pathway_comparison))] %>%
  order_rows() %>%
  mutate(found_in = factor(found_in, levels = c("both", "all-genes background only", "sex-biased background only"))) %>%
  arrange(effect, tissue, found_in, padj_all, padj_sb) %>%
  mutate(across(c(effect, tissue, found_in), as.character))

# Column descriptions (only those present in the tables are written to the README)
col_desc <- c(
  effect         = "Gene set tested: GHE = sex-biased genes with a gonadal hormone effect; SCE = sex-biased genes with a sex chromosome complement effect",
  tissue         = "Tissue",
  ID             = "Reactome pathway identifier",
  Description    = "Reactome pathway name",
  GeneRatio      = "Input genes annotated to the pathway / input genes annotated to any Reactome pathway",
  BgRatio        = "Background genes annotated to the pathway / background genes annotated to any Reactome pathway",
  RichFactor     = "Input genes in the pathway / all background genes in the pathway",
  FoldEnrichment = "GeneRatio divided by BgRatio",
  zScore         = "Enrichment z-score",
  pvalue         = "Over-representation p-value (one-sided hypergeometric test)",
  p.adjust       = "Benjamini-Hochberg adjusted p-value (FDR) within each tissue and gene set",
  qvalue         = "Storey q-value",
  Count          = "Number of input genes in the pathway",
  geneID         = "Input genes in the pathway (gene symbols), separated by '/'"
)
comp_desc <- c(
  effect      = "Gene set tested (GHE or SCE)",
  tissue      = "Tissue",
  ID          = "Reactome pathway identifier",
  Description = "Reactome pathway name",
  found_in    = "Background(s) with which the pathway was significant: both; all-genes background only; sex-biased background only",
  padj_all    = "FDR with the all-genes background (main analysis); empty if not significant",
  genes_all   = "Number of input genes in the pathway, all-genes background",
  padj_sb     = "FDR with the sex-biased-genes background (sensitivity analysis); empty if not significant",
  genes_sb    = "Number of input genes in the pathway, sex-biased-genes background"
)

assign("desc_table", function(cols, desc, sheet) {
  data.frame(Sheet = sheet, Column = cols,
             Description = ifelse(cols %in% names(desc), desc[cols], "[CHECK] add description"),
             stringsAsFactors = FALSE)
})
col_table <- bind_rows(desc_table(cols, col_desc, "Significant_FDR0.05 and All_results"),
                       desc_table(names(comp_res), comp_desc, "Background_comparison"))

readme_top <- data.frame(
  Field = c("Title", "Description", "Input gene sets", "Background (main analysis)", "Background (sensitivity analysis)",
            "Method", "Multiple testing", "Pathways shown in figures", "Tissues", "Gene sets", "Sheets", "", "Column descriptions"),
  Value = c(
    "Supplementary Table SX. Reactome pathway over-representation analysis of GHE and SCE genes",
    "Over-representation of Reactome pathways among sex-biased genes showing gonadal hormone effects (GHE) and sex chromosome complement effects (SCE) in each rat tissue.",
    "GHE and SCE DEGs (FDR < 0.05) among sex-biased genes, per tissue. Gene sets with fewer than 3 genes (or fewer than 3 genes mapped to Entrez IDs) were not tested.",
    "All genes tested in the wild-type sex comparison in that tissue.",
    "Only the sex-biased genes from which GHE and SCE genes were identified in that tissue. Pathways significant with both backgrounds are enriched among GHE or SCE genes beyond what is expected for sex-biased genes in general.",
    "ReactomePA::enrichPathway (organism = rat). Gene symbols were converted to NCBI Entrez IDs using the rat RefSeq (GRCr8) annotation and converted back to symbols for reporting. Package defaults were used for pathway size limits (10-500 genes).",
    paste0("Benjamini-Hochberg correction within each tissue and gene set; pathways with FDR < ", fdr, " considered significant."),
    "Pathways with FDR < 0.05 and at least 2 genes, using the all-genes background.",
    paste(unique(all_res$tissue), collapse = ", "),
    paste(unique(all_res$effect), collapse = ", "),
    paste0("Significant_FDR0.05: pathways with FDR < ", fdr, ", all-genes background (", nrow(sig_res), " rows). ",
           "All_results: all tested pathways, all-genes background (", nrow(all_res), " rows). ",
           "Background_comparison: pathways significant (FDR < 0.05, at least 2 genes) with either background, and which background(s) (",
           nrow(comp_res), " rows)."),
    "",
    ""),
  stringsAsFactors = FALSE
)

# Build workbook
wb   <- createWorkbook()
hdr  <- createStyle(textDecoration = "bold", fgFill = "#E7E6E6", border = "bottom", wrapText = TRUE, valign = "top")
bold <- createStyle(textDecoration = "bold", valign = "top")
wrap <- createStyle(wrapText = TRUE, valign = "top")
sci  <- createStyle(numFmt = "0.00E+00")

addWorksheet(wb, "README")
writeData(wb, "README", readme_top, colNames = FALSE)
start_cols <- nrow(readme_top) + 1
writeData(wb, "README", col_table, startRow = start_cols, colNames = TRUE, headerStyle = hdr)
addStyle(wb, "README", bold, rows = 1:nrow(readme_top), cols = 1, gridExpand = TRUE)
addStyle(wb, "README", wrap, rows = 1:(start_cols + nrow(col_table)), cols = 2:3, gridExpand = TRUE, stack = TRUE)
setColWidths(wb, "README", cols = 1:3, widths = c(34, 28, 100))

sheets <- list("Significant_FDR0.05" = sig_res, "All_results" = all_res, "Background_comparison" = comp_res)
for (sh in names(sheets)) {
  dat <- sheets[[sh]]
  addWorksheet(wb, sh)
  writeData(wb, sh, dat, headerStyle = hdr, withFilter = TRUE)
  freezePane(wb, sh, firstRow = TRUE)
  widths <- ifelse(names(dat) == "Description", 55,
                   ifelse(names(dat) == "geneID", 80,
                          ifelse(names(dat) == "found_in", 26, 14)))
  setColWidths(wb, sh, cols = seq_along(dat), widths = widths)
  p_cols <- which(names(dat) %in% c("pvalue", "p.adjust", "qvalue", "padj_all", "padj_sb"))
  if (length(p_cols) && nrow(dat) > 0) addStyle(wb, sh, sci, rows = 2:(nrow(dat) + 1), cols = p_cols, gridExpand = TRUE)
}

saveWorkbook(wb, out_file, overwrite = TRUE)
message("Saved: ", out_file)
dplyr::count(comp_res, effect, found_in)

## Supp. table 2: mouse FCG differential expression (sex-biased, GHE, SCE), all tissues ####
library(dplyr)
library(tidyr)
library(openxlsx)

base     <- "/pvol/Manuscript-basis_across_tissues"
out_file <- file.path(base, "SUPP_material/TableSX_Mouse_FCG_DEGs.xlsx")
fdr      <- 0.05

FCG_MOUSE_lm_stats <- readRDS(file.path(base, "FCG_mouse_results_by_tissue.RDS"))
tissues <- names(FCG_MOUSE_lm_stats)

# One results table for one tissue and analysis, with tissue and gene first and a significance flag
assign("mouse_table", function(tiss, analysis) {
  x  <- FCG_MOUSE_lm_stats[[tiss]]
  x  <- x[[grep("^dds", names(x), value = TRUE)[1]]]
  tb <- switch(analysis,
               sb  = x$sex_effect$sex,
               GHE = x$main_SCE_GHE$GHE,
               SCE = x$main_SCE_GHE$SCE)
  tb <- as.data.frame(tb)
  if (!"gene" %in% names(tb)) tb$gene <- rownames(tb)
  if (!"log2FoldChange" %in% names(tb) && "log2FC" %in% names(tb)) tb <- dplyr::rename(tb, log2FoldChange = log2FC)
  rownames(tb) <- NULL
  
  # Direction check: Xist should be higher in females / XX, so its log2FC should be negative
  if (analysis %in% c("sb", "SCE")) {
    xi <- which(toupper(tb$gene) == "XIST")
    if (length(xi) && !is.na(tb$log2FoldChange[xi[1]]) && tb$log2FoldChange[xi[1]] > 0)
      warning(tiss, " ", analysis, ": Xist log2FC > 0 - this contrast may be flipped")
  }
  
  tb %>%
    mutate(tissue = tiss,
           significant = ifelse(!is.na(padj) & padj < fdr, "yes", "no")) %>%
    dplyr::select(tissue, gene, any_of(c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")),
                  significant, everything()) %>%
    arrange(padj)
})

sheets <- list(
  Sex_biased = bind_rows(lapply(tissues, mouse_table, analysis = "sb")),
  GHE        = bind_rows(lapply(tissues, mouse_table, analysis = "GHE")),
  SCE        = bind_rows(lapply(tissues, mouse_table, analysis = "SCE"))
)
sheets <- lapply(sheets, function(d) d %>% mutate(tissue = factor(tissue, levels = tissues)) %>%
                   arrange(tissue, padj) %>% mutate(tissue = as.character(tissue)))

# Number of genes tested and significant per tissue and analysis
deg_counts <- bind_rows(lapply(names(sheets), function(s) {
  sheets[[s]] %>% group_by(tissue) %>%
    summarise(genes_tested = sum(!is.na(padj)), significant = sum(significant == "yes"), .groups = "drop") %>%
    mutate(analysis = s, .before = 1)
}))
print(deg_counts, n = Inf)

# Model formulas per tissue (GEO study, sex effect and GHE/SCE designs), as saved with the results
model_tbl <- bind_rows(lapply(tissues, function(tiss) {
  nm <- grep("^dds", names(FCG_MOUSE_lm_stats[[tiss]]), value = TRUE)[1]
  f  <- FCG_MOUSE_lm_stats[[tiss]][[nm]]$formulas
  data.frame(tissue = tiss, GEO = sub("^dds_", "", nm), model = names(f), design = unname(f))
}))

# Sample sizes per tissue and genotype (from the cached sample-count table, if present)
counts_cache <- file.path(base, "R_markdown/sample_counts_by_species.RDS")
n_tbl <- if (file.exists(counts_cache)) {
  readRDS(counts_cache) %>%
    dplyr::filter(species == "Mouse") %>%
    pivot_wider(id_cols = tissue, names_from = genotype, values_from = n, values_fill = 0)
} else NULL

# README
col_desc <- c(
  tissue         = "Tissue",
  gene           = "Gene symbol",
  baseMean       = "Mean of normalized counts across the samples in the model",
  log2FoldChange = "Log2 fold change (direction given for each sheet above)",
  lfcSE          = "Standard error of the log2 fold change",
  stat           = "Wald statistic",
  pvalue         = "Wald test p-value",
  padj           = "Benjamini-Hochberg adjusted p-value (FDR): Sex_biased, across all tested genes in the tissue; GHE and SCE, across the sex-biased genes of the tissue",
  significant    = paste0("yes if padj < ", fdr)
)
all_cols  <- unique(unlist(lapply(sheets, names)))
col_table <- data.frame(Column = all_cols,
                        Description = ifelse(all_cols %in% names(col_desc), col_desc[all_cols], "[CHECK] add description"),
                        stringsAsFactors = FALSE)

readme_top <- data.frame(
  Field = c("Title", "Description", "Data source", "Tissues", "Gene filtering", "Covariates", "Sex_biased sheet",
            "GHE sheet", "SCE sheet", "Multiple testing", "Sheets"),
  Value = c(
    "Supplementary Table SX. Differential expression in four core genotypes (FCG) mice",
    "Sex-biased genes, and gonadal hormone effect (GHE) and sex chromosome complement effect (SCE) among the sex-biased genes, in each mouse FCG tissue, analysed with the same DESeq2 pipeline as the rat data.",
    "Publicly available FCG mouse RNA-seq data, reanalysed here: lung GSE162853, hippocampus GSE184098, liver GSE202977, spleen GSE244866 (one study per tissue).",
    paste(tissues, collapse = ", "),
    "Per tissue and analysis: genes retained if they had >= 10 counts in at least as many samples as the smallest group (sex effect: XX females or XY males; GHE/SCE: the four gonad x chromosome groups).",
    "Study covariates included where they varied within the samples analysed: lung, condition; liver, treatment (statin vs chow diet). Exact designs are listed under Models below.",
    "Sex effect: XY males with testes vs XX females with ovaries; positive log2FC = higher in males. All tested genes.",
    "Gonadal hormone effect: testes vs ovaries, from the model including gonad type and sex chromosome complement (XX and XY animals with ovaries or testes), fitted on all filtered genes and tested within the sex-biased genes; positive log2FC = higher in animals with testes.",
    "Sex chromosome complement effect: XY vs XX, from the same model, tested within the sex-biased genes; positive log2FC = higher in XY animals.",
    paste0("Benjamini-Hochberg correction within each tissue: across all tested genes for the sex effect, and across the sex-biased genes for GHE and SCE; genes with FDR < ", fdr, " considered significant."),
    "Sex_biased (all tested genes), GHE and SCE (sex-biased genes), for all tissues (filter by the tissue and significant columns)"),
  stringsAsFactors = FALSE
)

wb   <- createWorkbook()
hdr  <- createStyle(textDecoration = "bold", fgFill = "#E7E6E6", border = "bottom", wrapText = TRUE, valign = "top")
bold <- createStyle(textDecoration = "bold", valign = "top")
wrap <- createStyle(wrapText = TRUE, valign = "top")
sci  <- createStyle(numFmt = "0.00E+00")

addWorksheet(wb, "README")
r <- 1
writeData(wb, "README", readme_top, startRow = r, colNames = FALSE)
addStyle(wb, "README", bold, rows = r:(r + nrow(readme_top) - 1), cols = 1, gridExpand = TRUE)
r <- r + nrow(readme_top) + 1

writeData(wb, "README", "Number of genes tested and significant", startRow = r); addStyle(wb, "README", bold, rows = r, cols = 1)
writeData(wb, "README", deg_counts, startRow = r + 1, headerStyle = hdr)
r <- r + nrow(deg_counts) + 3

writeData(wb, "README", "Models", startRow = r); addStyle(wb, "README", bold, rows = r, cols = 1)
writeData(wb, "README", model_tbl, startRow = r + 1, headerStyle = hdr)
r <- r + nrow(model_tbl) + 3

if (!is.null(n_tbl)) {
  writeData(wb, "README", "Samples per tissue and genotype", startRow = r); addStyle(wb, "README", bold, rows = r, cols = 1)
  writeData(wb, "README", n_tbl, startRow = r + 1, headerStyle = hdr)
  r <- r + nrow(n_tbl) + 3
}

writeData(wb, "README", "Column descriptions", startRow = r); addStyle(wb, "README", bold, rows = r, cols = 1)
writeData(wb, "README", col_table, startRow = r + 1, headerStyle = hdr)
addStyle(wb, "README", wrap, rows = 1:(r + nrow(col_table) + 1), cols = 2:4, gridExpand = TRUE, stack = TRUE)
setColWidths(wb, "README", cols = 1:4, widths = c(28, 70, 40, 18))

for (sh in names(sheets)) {
  dat <- sheets[[sh]]
  addWorksheet(wb, sh)
  writeData(wb, sh, dat, headerStyle = hdr, withFilter = TRUE)
  freezePane(wb, sh, firstRow = TRUE)
  setColWidths(wb, sh, cols = seq_along(dat), widths = ifelse(names(dat) == "gene", 18, 13))
  p_cols <- which(names(dat) %in% c("pvalue", "padj"))
  if (length(p_cols)) addStyle(wb, sh, sci, rows = 2:(nrow(dat) + 1), cols = p_cols, gridExpand = TRUE)
}

saveWorkbook(wb, out_file, overwrite = TRUE)
message("Saved: ", out_file)

## Supp. table: phenotype data for all rat samples ####
library(dplyr)
library(tidyr)
library(openxlsx)

base     <- "/pvol/Manuscript-basis_across_tissues"
out_dir  <- file.path(base, "SUPP_material")
out_file <- file.path(out_dir, "TableSX_Rat_sample_phenotypes.xlsx")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

pheno <- as.data.frame(readRDS(file.path(base, "FILES_FINAL/pheno_final.RDS")))
message(nrow(pheno), " samples, ", ncol(pheno), " columns: ", paste(names(pheno), collapse = ", "))

# Keep sample IDs if they are stored as row names
if (!is.null(rownames(pheno)) && !all(rownames(pheno) == as.character(seq_len(nrow(pheno))))) {
  pheno <- tibble::rownames_to_column(pheno, "sample_id")
}

# Genotype label as used in the figures (chromosome complement + F = ovaries / M = testes)
if (!"genotype" %in% names(pheno) && all(c("chromosomes", "gonads") %in% names(pheno))) {
  pheno$genotype <- paste0(pheno$chromosomes, "_", ifelse(pheno$gonads == "T", "M", "F"))
}

genotype_order <- c("XX_F", "XY_F", "XO_F", "XXY_F", "XX_M", "XY_M", "XYY_M")
samples <- pheno %>%
  mutate(across(where(is.factor), as.character)) %>%
  arrange(tissue, factor(genotype, levels = genotype_order))

# Summary: samples per tissue and genotype, with totals
summary_geno <- samples %>%
  dplyr::count(tissue, genotype) %>%
  pivot_wider(names_from = genotype, values_from = n, values_fill = 0)
summary_geno <- summary_geno[, c("tissue", intersect(genotype_order, names(summary_geno)),
                                 setdiff(names(summary_geno), c("tissue", genotype_order)))]
summary_geno$Total <- rowSums(summary_geno[, -1, drop = FALSE])
summary_geno <- bind_rows(summary_geno,
                          summarise(summary_geno, tissue = "Total", across(-tissue, sum)))

# Summary: samples per tissue and generation/batch, if those columns exist
batch_col <- intersect(c("gen_batch", "batch", "generation"), names(samples))[1]
summary_batch <- if (!is.na(batch_col)) {
  samples %>% dplyr::count(tissue, .data[[batch_col]]) %>%
    pivot_wider(names_from = all_of(batch_col), values_from = n, values_fill = 0)
} else NULL

# Column descriptions; anything not listed is marked [CHECK]
col_desc <- c(
  sample_id   = "Sample identifier",
  `Sample.#`  = "Sample number",
  Sample.Name = "Sample name",
  ID          = "Animal / sample ID",
  tissue      = "Tissue",
  chromosomes = "Sex chromosome complement (XX, XY, XO, XXY, XYY)",
  gonads      = "Gonad type: O = ovaries, T = testes",
  genotype    = "Sex chromosome complement and gonad type: F = ovaries, M = testes (as labelled in the figures)",
  group       = "Experimental group",
  numbX       = "Number of X chromosomes",
  numbY       = "Number of Y chromosomes",
  generation  = "Breeding generation",
  batch       = "Sequencing / processing batch",
  gen_batch   = "Combined generation and batch (used as a covariate in the models)",
  sizeFactor  = "DESeq2 size factor"
)
col_table <- data.frame(Column = names(samples),
                        Description = ifelse(names(samples) %in% names(col_desc), col_desc[names(samples)],
                                             "[CHECK] add description"),
                        stringsAsFactors = FALSE)

readme_top <- data.frame(
  Field = c("Title", "Description", "Samples", "Tissues", "Sheets", "Notes"),
  Value = c(
    "Supplementary Table SX. Rat sample information",
    "Phenotype and sample information for all rat samples included in the RNA-seq analyses.",
    paste0(nrow(samples), " samples"),
    paste(unique(samples$tissue), collapse = ", "),
    paste0("Samples: one row per sample. Summary: number of samples per tissue and genotype",
           if (!is.null(summary_batch)) paste0(", and per tissue and ", batch_col) else "", "."),
    "[CHECK] e.g. Sry-deleted (XY ovaries) and Sry-transgenic (XX testes) genotypes; samples removed after QC are not included"),
  stringsAsFactors = FALSE
)

# Build workbook
wb   <- createWorkbook()
hdr  <- createStyle(textDecoration = "bold", fgFill = "#E7E6E6", border = "bottom", wrapText = TRUE, valign = "top")
bold <- createStyle(textDecoration = "bold", valign = "top")
wrap <- createStyle(wrapText = TRUE, valign = "top")

addWorksheet(wb, "README")
writeData(wb, "README", readme_top, colNames = FALSE)
addStyle(wb, "README", bold, rows = 1:nrow(readme_top), cols = 1, gridExpand = TRUE)
r <- nrow(readme_top) + 2
writeData(wb, "README", "Column descriptions (Samples sheet)", startRow = r)
addStyle(wb, "README", bold, rows = r, cols = 1)
writeData(wb, "README", col_table, startRow = r + 1, headerStyle = hdr)
addStyle(wb, "README", wrap, rows = 1:(r + nrow(col_table) + 1), cols = 2, gridExpand = TRUE, stack = TRUE)
setColWidths(wb, "README", cols = 1:2, widths = c(28, 100))

addWorksheet(wb, "Samples")
writeData(wb, "Samples", samples, headerStyle = hdr, withFilter = TRUE)
freezePane(wb, "Samples", firstRow = TRUE)
setColWidths(wb, "Samples", cols = seq_along(samples), widths = "auto")

addWorksheet(wb, "Summary")
writeData(wb, "Summary", "Samples per tissue and genotype", startRow = 1)
addStyle(wb, "Summary", bold, rows = 1, cols = 1)
writeData(wb, "Summary", summary_geno, startRow = 2, headerStyle = hdr)
addStyle(wb, "Summary", bold, rows = nrow(summary_geno) + 2, cols = seq_along(summary_geno), gridExpand = TRUE)
if (!is.null(summary_batch)) {
  r <- nrow(summary_geno) + 5
  writeData(wb, "Summary", paste("Samples per tissue and", batch_col), startRow = r)
  addStyle(wb, "Summary", bold, rows = r, cols = 1)
  writeData(wb, "Summary", summary_batch, startRow = r + 1, headerStyle = hdr)
}
setColWidths(wb, "Summary", cols = 1:max(ncol(summary_geno), if (!is.null(summary_batch)) ncol(summary_batch) else 0),
             widths = 14)

saveWorkbook(wb, out_file, overwrite = TRUE)
message("Saved: ", out_file)
summary_geno

## Supp. table: genes correlated with HR and transcriptional modifiers ####
library(DESeq2)
library(dplyr)
library(openxlsx)

base     <- "/pvol/Manuscript-basis_across_tissues"
supp_dir <- file.path(base, "SUPP_material")
out_file <- file.path(supp_dir, "TableSX_regulator_within_genotype_associations.xlsx")

GHE_SCE_sbgenes_by_tissue <- readRDS(file.path(base, "R_markdown/GHE_SCE_sbgenes_by_tissue.RDS"))
XY_dosage_sbSCE_by_tissue <- readRDS(file.path(base, "R_markdown/XY_dosage_sbSCE_by_tissue.RDS"))
assoc <- readRDS(file.path(base, "R_markdown/regulator_within_genotype_association_nondirectional_vst.RDS"))

tissue_names <- c(muscle = "Skeletal muscle", spleen = "Spleen", kidney = "Kidney",
                  "substantia nigra" = "Substantia nigra", lung = "Lung", PFC = "PFC")
tissue_short <- c(muscle = "Muscle", spleen = "Spleen", kidney = "Kidney",
                  "substantia nigra" = "SN", lung = "Lung", PFC = "PFC")

# X-linked genes that escape X inactivation, checked for within-genotype co-variation with significant X-linked modifiers
x_escapee_panel <- c("Kdm6a", "Kdm5c", "Zfx", "Ddx3x", "Usp9x", "Eif2s3", "Uba1", "Ube1x")

# Significant associations (permutation FDR < 0.05)
sig <- assoc$summary %>% dplyr::filter(padj < 0.05) %>% arrange(class, regulator, tissue)

# One table per significant association: within-genotype correlation of each target gene, plus its own effect from the paper's pipeline
assign("association_sheet", function(tiss, cls, reg) {
  g <- assoc$genes %>% dplyr::filter(tissue == tiss, class == cls, regulator == reg)
  if (cls == "Hormone receptor vs GHE genes") {
    r <- as.data.frame(GHE_SCE_sbgenes_by_tissue[[tiss]]$res_GHE)
    eff <- tibble(gene = rownames(r), Chromosome = as.character(r$Chromosome),
                  target_effect_log2FC = r$log2FoldChange, target_effect_FDR = r$padj)
    eff_label <- "GHE (testes vs ovaries)"
  } else {
    r <- as.data.frame(XY_dosage_sbSCE_by_tissue[[tiss]]$res_X)
    eff <- tibble(gene = rownames(r), Chromosome = as.character(r$Chromosome),
                  target_effect_log2FC = r$log2FoldChange, target_effect_FDR = r$padj_SCE_subset)
    eff_label <- "X dosage (per additional X; FDR within SCE genes)"
  }
  g %>%
    left_join(eff, by = "gene") %>%
    transmute(Gene = gene,
              Chromosome,
              `Within-genotype r` = round(within_group_r, 3),
              `p value` = signif(p, 3),
              FDR = signif(padj, 3),
              `Significant (FDR < 0.05)` = ifelse(padj < 0.05, "yes", "no"),
              `Target gene effect` = eff_label,
              `Target gene effect log2FC` = round(target_effect_log2FC, 3),
              `Target gene effect FDR` = signif(target_effect_FDR, 3)) %>%
    arrange(`p value`)
})

sheets <- lapply(seq_len(nrow(sig)), function(i) association_sheet(sig$tissue[i], sig$class[i], sig$regulator[i]))
names(sheets) <- paste(tissue_short[sig$tissue], sig$regulator, sep = "_")

# Within-genotype co-variation of each significant X-linked modifier with other X escapees (same method as the main analysis)
assign("escapee_covariation", function(tiss, reg) {
  dds  <- XY_dosage_sbSCE_by_tissue[[tiss]]$dds
  E    <- assay(vst(dds, blind = FALSE))
  cd   <- as.data.frame(colData(dds))
  covs <- data.frame(group = droplevels(interaction(cd$chromosomes, cd$gonads, drop = TRUE)))
  if ("gen_batch" %in% names(cd) && length(unique(cd$gen_batch)) > 1) covs$gen_batch <- droplevels(factor(cd$gen_batch))
  Q      <- qr(model.matrix(~ ., data = covs))
  df_res <- ncol(dds) - Q$rank - 1
  others <- setdiff(intersect(x_escapee_panel, rownames(E)), reg)
  r_reg  <- qr.resid(Q, as.numeric(E[reg, ]))
  r_vals <- vapply(others, function(g) stats::cor(qr.resid(Q, as.numeric(E[g, ])), r_reg), numeric(1))
  p_vals <- 2 * pt(-abs(r_vals * sqrt(df_res / (1 - r_vals^2))), df_res)
  tibble(Tissue = unname(tissue_names[tiss]), Regulator = reg, Gene = others,
         `Within-genotype r` = round(unname(r_vals), 3), `p value` = signif(unname(p_vals), 3)) %>%
    arrange(desc(`Within-genotype r`))
})

x_sig <- sig %>% dplyr::filter(class == "X modifier vs autosomal X dosage genes")
covariation_tab <- bind_rows(lapply(seq_len(nrow(x_sig)), function(i) escapee_covariation(x_sig$tissue[i], x_sig$regulator[i])))
covariation_sheet_name <- paste0(paste(unique(x_sig$regulator), collapse = "_"), "_co-variation")
print(covariation_tab, n = Inf, width = Inf)

# Summary per sheet (for the README and the text)
summary_tab <- tibble(
  Sheet = names(sheets),
  Tissue = unname(tissue_names[sig$tissue]),
  Regulator = sig$regulator,
  `Target genes` = ifelse(sig$class == "Hormone receptor vs GHE genes", "GHE genes (excluding the receptor)", "Autosomal X dosage genes"),
  `Number of target genes` = sig$n_targets,
  `Mean r2 (observed)` = round(sig$mean_r2, 3),
  `Mean r2 (permutation mean)` = round(sig$mean_r2_null, 3),
  `Permutation FDR` = signif(sig$padj, 3),
  `Target genes with FDR < 0.05` = sapply(sheets, function(s) sum(s$`Significant (FDR < 0.05)` == "yes")),
  `Positive r (FDR < 0.05)` = sapply(sheets, function(s) sum(s$`Significant (FDR < 0.05)` == "yes" & s$`Within-genotype r` > 0)),
  `Negative r (FDR < 0.05)` = sapply(sheets, function(s) sum(s$`Significant (FDR < 0.05)` == "yes" & s$`Within-genotype r` < 0))
)
print(summary_tab, width = Inf)

readme_text <- c(
  "Within-genotype associations between candidate regulators and their target genes",
  "",
  "Each association sheet lists, for one regulator in one tissue whose within-genotype association with its target genes was significant (permutation FDR < 0.05), every target gene tested.",
  "Hormone receptors were tested against GHE genes (excluding the receptor itself) in XX and XY rats; X-linked modifiers were tested against autosomal X dosage genes in all genotypes.",
  "Expression was variance-stabilized (DESeq2 vst, blind = FALSE). For the regulator and each target gene, expression was regressed on genotype group (sex chromosome complement and gonad type) and generation/batch, and the residuals were used.",
  "Within-genotype r is the Pearson correlation between the regulator's residuals and the target gene's residuals across rats in that tissue.",
  "",
  "Columns",
  "Gene: target gene symbol.",
  "Chromosome: chromosome of the target gene.",
  "Within-genotype r: Pearson correlation between regulator and target gene residuals (positive = higher together; negative = one higher when the other is lower).",
  "p value: two-sided p value for the within-genotype correlation.",
  "FDR: Benjamini-Hochberg adjusted p value across all target genes of that regulator in that tissue.",
  "Significant (FDR < 0.05): whether the target gene's within-genotype correlation is significant on its own.",
  "Target gene effect: which effect of the target gene is reported in the next two columns.",
  "Target gene effect log2FC: GHE log2 fold change (testes vs ovaries) for GHE genes, or X dosage log2 fold change per additional X chromosome for X dosage genes.",
  "Target gene effect FDR: FDR of the target gene's GHE effect, or of its X dosage effect (calculated within SCE genes).",
  "",
  paste0("Sheet ", covariation_sheet_name),
  "Within-genotype correlation between each significant X-linked modifier and other X-linked genes that escape X inactivation, in the same tissue. Calculated as above (variance-stabilized expression from the X/Y dosage model; residuals after removing genotype group and generation/batch; Pearson correlation between residuals). Genes not expressed in that tissue are not listed.",
  "Within-genotype r: Pearson correlation between the modifier's residuals and the other gene's residuals across rats in that tissue.",
  "p value: two-sided p value for the within-genotype correlation.",
  "",
  "Summary of association sheets"
)

wb <- createWorkbook()
addWorksheet(wb, "README")
writeData(wb, "README", data.frame(README = readme_text), colNames = FALSE)
writeData(wb, "README", summary_tab, startRow = length(readme_text) + 1)
addStyle(wb, "README", createStyle(textDecoration = "bold", fontSize = 12), rows = 1, cols = 1)
addStyle(wb, "README", createStyle(textDecoration = "bold"),
         rows = c(8, which(readme_text == paste0("Sheet ", covariation_sheet_name)), length(readme_text)),
         cols = 1, gridExpand = TRUE)
addStyle(wb, "README", createStyle(textDecoration = "bold"), rows = length(readme_text) + 1,
         cols = seq_len(ncol(summary_tab)), gridExpand = TRUE)
setColWidths(wb, "README", cols = 1, widths = 60)
setColWidths(wb, "README", cols = 2:ncol(summary_tab), widths = "auto")

for (nm in names(sheets)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, sheets[[nm]], headerStyle = createStyle(textDecoration = "bold"))
  freezePane(wb, nm, firstRow = TRUE)
  setColWidths(wb, nm, cols = seq_len(ncol(sheets[[nm]])), widths = "auto")
}

addWorksheet(wb, covariation_sheet_name)
writeData(wb, covariation_sheet_name, covariation_tab, headerStyle = createStyle(textDecoration = "bold"))
freezePane(wb, covariation_sheet_name, firstRow = TRUE)
setColWidths(wb, covariation_sheet_name, cols = seq_len(ncol(covariation_tab)), widths = "auto")

saveWorkbook(wb, out_file, overwrite = TRUE)
message("Saved ", out_file)

## Supp. table: XCI escapees ####
library(dplyr)
library(openxlsx)

base     <- "/pvol/Manuscript-basis_across_tissues"
supp_dir <- file.path(base, "SUPP_material")

# 1. Find the XCI supplementary workbook (set xci_file to the right one after checking this list)
print(list.files(supp_dir, pattern = "XCI|xci|escape|Escape", full.names = TRUE))
xci_file <- list.files(supp_dir, pattern = "XCI|xci|escape|Escape", full.names = TRUE)[1]
message("Adding rat sheets to: ", xci_file)
print(getSheetNames(xci_file))

# 2. Rat X dosage results and escapee lists (as used for the escapee percentages)
x_escape_all <- readRDS(file.path(base, "R_markdown/x_escape_all_tissues.RDS"))
escapee_list <- readRDS(file.path(base, "R_markdown/xci_escapee_list_by_tissue.RDS"))

tissue_names <- c(muscle = "Skeletal muscle", spleen = "Spleen", kidney = "Kidney",
                  "substantia nigra" = "Substantia nigra", lung = "Lung", PFC = "PFC")

# Every X-linked gene tested in each tissue (Xist excluded), with whether it was classified as an escapee there
by_tissue <- tibble::as_tibble(x_escape_all) %>%
  dplyr::filter(!is.na(padj_X), gene != "Xist") %>%
  dplyr::distinct(tissue, gene, .keep_all = TRUE) %>%
  mutate(Escapee = ifelse(mapply(function(t, g) g %in% escapee_list[[t]], tissue, gene), "yes", "no"),
         tissue  = unname(tissue_names[tissue])) %>%
  relocate(tissue, gene, Escapee) %>%
  dplyr::rename(Tissue = tissue, Gene = gene) %>%
  arrange(Tissue, desc(Escapee == "yes"), Gene)

# Per-tissue summary, plus genes escaping in at least one tissue
per_tissue <- by_tissue %>%
  group_by(Tissue) %>%
  summarise(`X-linked genes tested` = dplyr::n_distinct(Gene),
            Escapees = dplyr::n_distinct(Gene[Escapee == "yes"]),
            .groups = "drop") %>%
  mutate(`Percent escapees` = round(100 * Escapees / `X-linked genes tested`, 1)) %>%
  arrange(desc(`Percent escapees`))

any_tissue <- by_tissue %>%
  group_by(Gene) %>%
  summarise(escapes = any(Escapee == "yes"), .groups = "drop")

summary_tab <- bind_rows(
  per_tissue,
  tibble(Tissue = "Any tissue (unique genes)",
         `X-linked genes tested` = nrow(any_tissue),
         Escapees = sum(any_tissue$escapes),
         `Percent escapees` = round(100 * mean(any_tissue$escapes), 1))
)
print(summary_tab, width = Inf)

# 3. Add the two rat sheets to the existing workbook (backup saved first; existing sheets untouched)
file.copy(xci_file, sub("\\.xlsx$", "_backup_before_rat.xlsx", xci_file), overwrite = TRUE)
wb <- loadWorkbook(xci_file)
for (nm in c("Rat_escape_summary", "Rat_escape_by_tissue")) if (nm %in% names(wb)) removeWorksheet(wb, nm)

addWorksheet(wb, "Rat_escape_summary")
writeData(wb, "Rat_escape_summary", summary_tab, headerStyle = createStyle(textDecoration = "bold"))
setColWidths(wb, "Rat_escape_summary", cols = seq_len(ncol(summary_tab)), widths = "auto")

addWorksheet(wb, "Rat_escape_by_tissue")
writeData(wb, "Rat_escape_by_tissue", by_tissue, headerStyle = createStyle(textDecoration = "bold"))
freezePane(wb, "Rat_escape_by_tissue", firstRow = TRUE)
setColWidths(wb, "Rat_escape_by_tissue", cols = seq_len(ncol(by_tissue)), widths = "auto")

# Describe the new sheets at the end of the README sheet, if there is one
if ("README" %in% names(wb)) {
  readme_old <- read.xlsx(xci_file, sheet = "README", colNames = FALSE, skipEmptyRows = FALSE)
  start_row  <- nrow(readme_old) + 2
  readme_add <- c(
    "Rat_escape_summary: number and percentage of X-linked genes classified as X-inactivation escapees in each rat tissue, and the number of unique X-linked genes escaping in at least one tissue. Escapees: X dosage FDR < 0.05 and more than 10% higher expression per additional X chromosome (log2FC > log2(1.1)). Xist excluded.",
    "Rat_escape_by_tissue: every X-linked gene tested in each rat tissue (Xist excluded), its X dosage results, and whether it was classified as an escapee in that tissue."
  )
  writeData(wb, "README", data.frame(readme_add), startRow = start_row, colNames = FALSE)
}

saveWorkbook(wb, xci_file, overwrite = TRUE)
message("Saved ", xci_file)

## Supp. table: Seq platforms
library(dplyr)

base       <- "/pvol/Manuscript-basis_across_tissues"
pheno_file <- file.path(base, "FILES_FINAL/pheno_final.RDS")

pheno <- readRDS(pheno_file)

# Backup of the original before adding the column
file.copy(pheno_file, sub("\\.RDS$", "_backup_before_facility.RDS", pheno_file), overwrite = TRUE)

# Sequencing facility from batch (exact batch names); all other batches = BGI
pheno$sequencing_facility <- dplyr::case_when(
  as.character(pheno$batch) == "M_2"       ~ "Macrogen-2",
  as.character(pheno$batch) == "M_batch"   ~ "Macrogen-1",
  as.character(pheno$batch) == "PFC_batch" ~ "Ramaciotti",
  TRUE                                     ~ "BGI"
)

# Check: every batch and the facility it was assigned
print(table(batch = pheno$batch, facility = pheno$sequencing_facility))
print(table(pheno$sequencing_facility))

saveRDS(pheno, pheno_file)
message("Saved ", pheno_file)

## Supp. table: GHE SCE and X/Y dosage antag/balancing genes ####
library(dplyr)
library(purrr)
library(writexl)

base <- "/pvol/Manuscript-basis_across_tissues"
ghe_sce_all          <- readRDS(file.path(base, "R_markdown/GHE_SCE_all_genes.RDS"))
xy_all               <- readRDS(file.path(base, "R_markdown/XY_dosage_all_genes.RDS"))
sex_effect_by_tissue <- readRDS(file.path(base, "R_markdown/sex_effect_by_tissue.RDS"))

tissue_order_fig <- names(sort(sapply(sex_effect_by_tissue, function(x) length(x$sb_genes)), decreasing = TRUE))

# Find a unique column whose name matches all patterns and none of the excluded ones
assign("pick_col", function(cols, include, exclude = NULL, ignore_case = TRUE, required = TRUE) {
  hit <- Reduce(`&`, lapply(include, function(p) grepl(p, cols, ignore.case = ignore_case)))
  if (!is.null(exclude)) hit <- hit & !grepl(exclude, cols, ignore.case = TRUE)
  if (sum(hit) != 1) {
    if (!required) return(NULL)
    stop("Could not find a unique column for: ", paste(include, collapse = " + "),
         "\nColumns are: ", paste(cols, collapse = ", "))
  }
  cols[hit]
})

assign("lab", function(t) if (exists("tissue_label")) tissue_label(t) else t)

# GHE and SCE columns (all genes)
g     <- ghe_sce_all$genes
gcols <- names(g)
g_tissue   <- pick_col(gcols, "tissue")
g_gene     <- pick_col(gcols, "gene|symbol")
g_ghe_lfc  <- pick_col(gcols, c("GHE", "lfc|log2|fc|estimate"), exclude = "padj|fdr|adj|pval")
g_ghe_padj <- pick_col(gcols, c("GHE", "padj|fdr|adj"))
g_sce_lfc  <- pick_col(gcols, c("SCE", "lfc|log2|fc|estimate"), exclude = "padj|fdr|adj|pval")
g_sce_padj <- pick_col(gcols, c("SCE", "padj|fdr|adj"))

# X and Y dosage columns, autosomal genes only
x     <- if (is.data.frame(xy_all)) xy_all else xy_all$genes
xcols <- names(x)
x_tissue <- pick_col(xcols, "tissue")
x_gene   <- pick_col(xcols, "gene|symbol")
x_x_lfc  <- pick_col(xcols, c("(^|[^A-Za-z])X([^A-Za-z]|$)|numbX", "lfc|log2|fc|estimate"),
                     exclude = "padj|fdr|adj|pval", ignore_case = FALSE)
x_x_padj <- pick_col(xcols, c("(^|[^A-Za-z])X([^A-Za-z]|$)|numbX", "padj|fdr|adj"), ignore_case = FALSE)
x_y_lfc  <- pick_col(xcols, c("(^|[^A-Za-z])Y([^A-Za-z]|$)|numbY", "lfc|log2|fc|estimate"),
                     exclude = "padj|fdr|adj|pval", ignore_case = FALSE)
x_y_padj <- pick_col(xcols, c("(^|[^A-Za-z])Y([^A-Za-z]|$)|numbY", "padj|fdr|adj"), ignore_case = FALSE)
x_chr    <- pick_col(xcols, "^chr|chromosome", required = FALSE)
cat("X/Y columns:", x_tissue, x_gene, x_x_lfc, x_x_padj, x_y_lfc, x_y_padj,
    if (is.null(x_chr)) "(no chromosome column: table assumed autosomal only)" else x_chr, "\n")
if (!is.null(x_chr)) x <- x[!grepl("\\bX\\b|\\bY\\b|^chrX$|^chrY$|^MT$|^chrM$", x[[x_chr]]), ]

# Summary: genes (FDR < 0.05) for two effects among all genes tested per tissue
assign("summary_sheet", function(d_all, tissue_col, padj1, padj2, name1, name2, tested_name) {
  map_dfr(tissue_order_fig, function(tiss) {
    d  <- d_all[d_all[[tissue_col]] == tiss, ]
    n  <- nrow(d)
    n1 <- sum(d[[padj1]] < 0.05, na.rm = TRUE)
    n2 <- sum(d[[padj2]] < 0.05, na.rm = TRUE)
    out <- tibble(Tissue = lab(tiss), tested = n, a = n1, a_pct = round(100 * n1 / n, 1),
                  b = n2, b_pct = round(100 * n2 / n, 1))
    names(out) <- c("Tissue", tested_name, name1, paste0(name1, " (%)"), name2, paste0(name2, " (%)"))
    out
  })
})

# One row per significant gene per tissue, ordered by tissue then FDR
assign("gene_sheet", function(d_all, tissue_col, gene_col, lfc_col, padj_col) {
  map_dfr(tissue_order_fig, function(tiss) {
    d <- d_all[d_all[[tissue_col]] == tiss, ]
    d <- d[which(d[[padj_col]] < 0.05), ]
    tibble(Tissue = rep(lab(tiss), nrow(d)),
           Gene   = d[[gene_col]],
           log2FC = d[[lfc_col]],
           FDR    = d[[padj_col]]) %>%
      arrange(FDR)
  })
})

summary_tab <- summary_sheet(g, g_tissue, g_ghe_padj, g_sce_padj, "GHE genes", "SCE genes", "Genes tested")
ghe_genes   <- gene_sheet(g, g_tissue, g_gene, g_ghe_lfc, g_ghe_padj)
sce_genes   <- gene_sheet(g, g_tissue, g_gene, g_sce_lfc, g_sce_padj)

xy_summary_tab <- summary_sheet(x, x_tissue, x_x_padj, x_y_padj, "X dosage genes", "Y dosage genes",
                                "Autosomal genes tested")
x_genes <- gene_sheet(x, x_tissue, x_gene, x_x_lfc, x_x_padj)
y_genes <- gene_sheet(x, x_tissue, x_gene, x_y_lfc, x_y_padj)

readme <- data.frame(Item = c(
  "Title", "Description",
  "GHE and SCE: animals", "GHE and SCE: model", "Gonadal hormone effect (GHE)", "Sex chromosome effect (SCE)",
  "GHE and SCE: genes tested",
  "X and Y dosage: animals", "X and Y dosage: model", "X dosage effect", "Y dosage effect",
  "X and Y dosage: genes tested",
  "Significance", "Order", "", "SHEETS",
  "Summary", "GHE_genes", "SCE_genes", "XY_Summary", "X_dosage_genes", "Y_dosage_genes"
), Description = c(
  "Supplementary Table SX. Gonadal hormone effect (GHE), sex chromosome effect (SCE), X dosage and Y dosage genes among all genes tested in each rat tissue",
  "Number and percentage of genes with a gonadal hormone effect, a sex chromosome effect, an X dosage effect or a Y dosage effect in each rat tissue, tested across all genes regardless of sex-biased expression in wild types, with the list of significant genes.",
  "Sry-modified rats with XX or XY sex chromosomes and ovaries or testes (XX females, XY females, XX males, XY males).",
  "DESeq2, per tissue, with gonad type (testes vs ovaries), sex chromosome complement (XY vs XX), and generation and batch as terms in the model; Wald test for each effect.",
  "Difference in expression between animals with testes and animals with ovaries. Positive log2FC = higher with testes.",
  "Difference in expression between XY and XX animals. Positive log2FC = higher in XY.",
  "All genes in the DESeq2 analysis of each tissue (Genes tested in the Summary sheet).",
  "All genotypes: XX, XO, XY, XXY females and XX, XY, XYY males.",
  "DESeq2, per tissue, with number of X chromosomes, number of Y chromosomes, gonad type, and generation and batch as terms in the model; Wald test for each dosage term.",
  "Change in expression per additional X chromosome. Positive log2FC = higher with more X chromosomes.",
  "Change in expression per additional Y chromosome. Positive log2FC = higher with more Y chromosomes.",
  "All autosomal genes in the DESeq2 analysis of each tissue (Autosomal genes tested in the XY_Summary sheet).",
  "FDR: Benjamini-Hochberg adjusted p-value across all genes tested in that tissue; genes with FDR < 0.05 are significant for that effect. Genes with no FDR (set to NA by DESeq2 for outliers or low counts) are counted as tested but not as significant.",
  "Tissues ordered by number of sex-biased genes (largest first); genes within each tissue ordered by FDR.",
  "", "",
  "Per tissue: genes tested, number of GHE and SCE genes, and each as a percentage of genes tested.",
  "GHE genes per tissue: gene, GHE log2FC (testes vs ovaries) and FDR.",
  "SCE genes per tissue: gene, SCE log2FC (XY vs XX) and FDR.",
  "Per tissue: autosomal genes tested, number of X dosage and Y dosage genes, and each as a percentage of autosomal genes tested.",
  "X dosage genes per tissue: gene, log2FC per additional X chromosome and FDR.",
  "Y dosage genes per tissue: gene, log2FC per additional Y chromosome and FDR."
))

write_xlsx(list(README = readme, Summary = summary_tab, GHE_genes = ghe_genes, SCE_genes = sce_genes,
                XY_Summary = xy_summary_tab, X_dosage_genes = x_genes, Y_dosage_genes = y_genes),
           file.path(base, "SUPP_material/TableSX_GHE_SCE_XY_dosage_all_genes.xlsx"))

##Report QC ####
library(dplyr)
library(purrr)

base  <- "/pvol/Manuscript-basis_across_tissues"
pheno <- as.data.frame(readRDS(file.path(base, "FILES_FINAL/pheno_final.RDS")))
used  <- if ("sample" %in% names(pheno)) as.character(pheno$sample) else rownames(pheno)

# All Rsubread alignment summary files under /pvol (e.g. L_10_XX_F.BAM.summary)
files <- list.files("/pvol", pattern = "\\.(BAM|bam)\\.summary$", recursive = TRUE, full.names = TRUE)

assign("read_summary", function(f) {
  x <- read.table(f, header = FALSE, col.names = c("stat", "value"), stringsAsFactors = FALSE)
  v <- setNames(x$value, x$stat)
  tibble(sample     = sub("\\.(BAM|bam)\\.summary$", "", basename(f)),
         file       = f,
         total      = unname(v["Total_fragments"]),
         mapped     = unname(v["Mapped_fragments"]),
         unique     = unname(v["Uniquely_mapped_fragments"]))
})

qc <- map_dfr(files, read_summary) %>%
  mutate(pct_mapped = round(100 * mapped / total, 1),
         pct_unique = round(100 * unique / total, 1))

# Samples used in the analysis
qc_used <- qc %>% dplyr::filter(sample %in% used)

# Same sample found in more than one folder (check these are the same alignment)
dups <- qc_used %>% group_by(sample) %>% filter(n() > 1)
if (nrow(dups)) { cat("Samples with more than one summary file:\n"); print(dups %>% dplyr::select(sample, file, total, pct_unique), n = Inf) }

# Analyzed samples with no summary file found
missing <- setdiff(used, qc$sample)
cat("Analyzed samples:", length(used), " | with a summary file:", n_distinct(qc_used$sample),
    " | missing:", length(missing), "\n")
if (length(missing)) print(missing)

# Lowest values among the retained samples (use these as the thresholds in the methods)
cat("\nRetained samples, minimum total fragments:", format(min(qc_used$total), big.mark = ","),
    "\nRetained samples, minimum % uniquely mapped:", min(qc_used$pct_unique), "\n\n")

# The 10 lowest retained samples on each measure
qc_used %>% arrange(total) %>% dplyr::select(sample, total, pct_mapped, pct_unique) %>% head(10) %>% print()
qc_used %>% arrange(pct_unique) %>% dplyr::select(sample, total, pct_mapped, pct_unique) %>% head(10) %>% print()

# The excluded sample, for comparison
qc %>% dplyr::filter(sample == "L_10_XX_F") %>% dplyr::select(sample, total, pct_mapped, pct_unique) %>% print()