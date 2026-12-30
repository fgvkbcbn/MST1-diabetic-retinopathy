PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", normalizePath(getwd()))

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(org.Mm.eg.db)
})

set.seed(42)

INPUT_DIR <- file.path(PROJECT_ROOT, "3_Results", "2_Transcriptome_Analysis", "01_bulk_preprocess")
RESULTS_DIR <- file.path(PROJECT_ROOT, "3_Results", "2_Transcriptome_Analysis", "03_bulk_de")
FIGURES_DIR <- file.path(PROJECT_ROOT, "4_Figures", "2_Transcriptome_Analysis", "03_bulk_de")
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

cat("=============================================================\n")
cat("Bulk Differential Expression Analysis\n")
cat("=============================================================\n")

cat("[1/7] Loading preprocessed data...\n")

dds <- readRDS(file.path(INPUT_DIR, "01_deseq2_object.rds"))
sample_info <- read.csv(file.path(INPUT_DIR, "01_sample_info.csv"), stringsAsFactors = FALSE)

dds$tissue <- factor(dds$tissue, levels = c("Retina", "Endothelial"))
dds$time_point <- factor(dds$time_point, levels = c("1m", "3m", "6m"))
dds$condition <- factor(dds$condition, levels = c("Sham", "Diabetic"))

cat("Sample distribution:\n")
print(table(colData(dds)$tissue, colData(dds)$condition, colData(dds)$time_point))

cat("[2/7] Strategy A: Full model ~ tissue + time_point + condition\n")

design(dds) <- ~ tissue + time_point + condition
dds_full <- DESeq(dds, fitType = "parametric")

res_full <- results(dds_full, contrast = c("condition", "Diabetic", "Sham"))
res_full <- lfcShrink(dds_full, coef = "condition_Diabetic_vs_Sham", type = "apeglm")

sig_full <- subset(res_full, padj < 0.05 & abs(log2FoldChange) > 0.5)
cat("Full model DEGs:", nrow(sig_full), "(Up:", sum(sig_full$log2FoldChange > 0, na.rm = TRUE),
    "Down:", sum(sig_full$log2FoldChange < 0, na.rm = TRUE), ")\n")

res_full_df <- as.data.frame(res_full)
res_full_df$gene <- rownames(res_full_df)
res_full_df$gene_symbol <- mapIds(org.Mm.eg.db, keys = rownames(res_full_df),
                                   column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
write.csv(res_full_df, file.path(RESULTS_DIR, "03_de_fullmodel.csv"), row.names = FALSE)

cat("[3/7] Strategy B1: Retina only\n")

dds_retina <- dds[, dds$tissue == "Retina"]
design(dds_retina) <- ~ time_point + condition
dds_retina <- DESeq(dds_retina, fitType = "parametric")
res_retina <- results(dds_retina, contrast = c("condition", "Diabetic", "Sham"))
res_retina <- lfcShrink(dds_retina, coef = "condition_Diabetic_vs_Sham", type = "apeglm")

sig_retina <- subset(res_retina, padj < 0.05 & abs(log2FoldChange) > 0.5)
cat("Retina DEGs:", nrow(sig_retina), "\n")

res_retina_df <- as.data.frame(res_retina)
res_retina_df$gene <- rownames(res_retina_df)
res_retina_df$gene_symbol <- mapIds(org.Mm.eg.db, keys = rownames(res_retina_df),
                                     column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
write.csv(res_retina_df, file.path(RESULTS_DIR, "03_de_retina.csv"), row.names = FALSE)

rm(dds_retina)
invisible(gc())

cat("[4/7] Strategy B2: Endothelial only\n")

dds_endo <- dds[, dds$tissue == "Endothelial"]
design(dds_endo) <- ~ time_point + condition
dds_endo <- DESeq(dds_endo, fitType = "parametric")
res_endo <- results(dds_endo, contrast = c("condition", "Diabetic", "Sham"))
res_endo <- lfcShrink(dds_endo, coef = "condition_Diabetic_vs_Sham", type = "apeglm")

sig_endo <- subset(res_endo, padj < 0.05 & abs(log2FoldChange) > 0.5)
cat("Endothelial DEGs:", nrow(sig_endo), "\n")

res_endo_df <- as.data.frame(res_endo)
res_endo_df$gene <- rownames(res_endo_df)
res_endo_df$gene_symbol <- mapIds(org.Mm.eg.db, keys = rownames(res_endo_df),
                                   column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
write.csv(res_endo_df, file.path(RESULTS_DIR, "03_de_endothelial.csv"), row.names = FALSE)

rm(dds_endo)
invisible(gc())

cat("[5/7] Strategy C: Interaction ~ tissue * condition + time_point\n")

design(dds) <- ~ tissue * condition + time_point
dds_interact <- DESeq(dds, fitType = "parametric")

res_interact <- results(dds_interact, name = "tissueEndothelial.conditionDiabetic")
sig_interact <- subset(res_interact, padj < 0.05 & abs(log2FoldChange) > 0.5)
cat("Interaction DEGs:", nrow(sig_interact), "\n")

res_interact_df <- as.data.frame(res_interact)
res_interact_df$gene <- rownames(res_interact_df)
res_interact_df$gene_symbol <- mapIds(org.Mm.eg.db, keys = rownames(res_interact_df),
                                       column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
write.csv(res_interact_df, file.path(RESULTS_DIR, "03_de_interaction.csv"), row.names = FALSE)

rm(dds_interact)
invisible(gc())

cat("[6/7] Strategy comparison...\n")

comparison_df <- data.frame(
  Strategy = c("Full Model", "Retina Only", "Endothelial Only", "Interaction"),
  Total_DEGs = c(nrow(sig_full), nrow(sig_retina), nrow(sig_endo), nrow(sig_interact)),
  Up_regulated = c(sum(sig_full$log2FoldChange > 0, na.rm = TRUE),
                   sum(sig_retina$log2FoldChange > 0, na.rm = TRUE),
                   sum(sig_endo$log2FoldChange > 0, na.rm = TRUE),
                   sum(sig_interact$log2FoldChange > 0, na.rm = TRUE)),
  Down_regulated = c(sum(sig_full$log2FoldChange < 0, na.rm = TRUE),
                     sum(sig_retina$log2FoldChange < 0, na.rm = TRUE),
                     sum(sig_endo$log2FoldChange < 0, na.rm = TRUE),
                     sum(sig_interact$log2FoldChange < 0, na.rm = TRUE))
)
write.csv(comparison_df, file.path(RESULTS_DIR, "03_de_strategy_comparison.csv"), row.names = FALSE)
print(comparison_df)

sig_genes_full <- rownames(sig_full)
sig_genes_retina <- rownames(sig_retina)
sig_genes_endo <- rownames(sig_endo)
overlap_df <- data.frame(
  Comparison = c("Full vs Retina", "Full vs Endothelial", "Retina-specific", "Endothelial-specific"),
  Overlap = c(length(intersect(sig_genes_full, sig_genes_retina)),
              length(intersect(sig_genes_full, sig_genes_endo)),
              length(setdiff(sig_genes_retina, sig_genes_full)),
              length(setdiff(sig_genes_endo, sig_genes_full)))
)
write.csv(overlap_df, file.path(RESULTS_DIR, "03_de_overlap.csv"), row.names = FALSE)

cat("[7/7] Generating plots...\n")

make_volcano <- function(res, title, filename) {
  png(file.path(FIGURES_DIR, filename), width = 1000, height = 800, res = 150)
  par(mar = c(5, 5, 4, 2))
  plot(res$log2FoldChange, -log10(res$pvalue), pch = 20, cex = 0.5, col = "grey70",
       xlab = expression(log[2]~Fold~Change), ylab = expression(-log[10]~P~value), main = title)
  sig_idx <- which(res$padj < 0.05 & abs(res$log2FoldChange) > 0.5)
  points(res$log2FoldChange[sig_idx], -log10(res$pvalue)[sig_idx],
         pch = 20, cex = 0.7, col = ifelse(res$log2FoldChange[sig_idx] > 0, "#E64B35", "#4DBBD5"))
  abline(v = c(-0.5, 0.5), col = "blue", lty = 2)
  abline(h = -log10(0.05), col = "blue", lty = 2)
  legend("topright", legend = c("Up", "Down", "NS"), col = c("#E64B35", "#4DBBD5", "grey70"), pch = 20)
  dev.off()
}

make_volcano(res_full, "Full Model: Diabetic vs Sham", "03_volcano_fullmodel.png")
make_volcano(res_retina, "Retina: Diabetic vs Sham", "03_volcano_retina.png")
make_volcano(res_endo, "Endothelial: Diabetic vs Sham", "03_volcano_endothelial.png")

saveRDS(dds_full, file.path(RESULTS_DIR, "03_deseq2_fullmodel_object.rds"))

cat("=============================================================\n")
cat("Bulk DE Analysis complete!\n")
cat("=============================================================\n")

capture.output(sessionInfo(), file = _si_f)
message("sessionInfo written to ", _si_f)
