PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", normalizePath(getwd()))

suppressPackageStartupMessages({
  library(DESeq2)
  library(org.Mm.eg.db)
  library(pheatmap)
})

set.seed(42)

DATA_DIR <- file.path(PROJECT_ROOT, "2_Data", "3_GSE313176", "Raw")
RESULTS_DIR <- file.path(PROJECT_ROOT, "3_Results", "2_Transcriptome_Analysis", "01_bulk_preprocess")
FIGURES_DIR <- file.path(PROJECT_ROOT, "4_Figures", "2_Transcriptome_Analysis", "01_bulk_preprocess")
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

cat("=============================================================\n")
cat("GSE313176 Bulk RNA-seq Preprocessing\n")
cat("=============================================================\n")

cat("[1/10] Reading count files...\n")

count_files <- list.files(DATA_DIR, pattern = "GSM.*\\.txt\\.gz$", full.names = TRUE)
cat("Found", length(count_files), "count files\n")

first_file <- read.delim(count_files[1], header = TRUE, stringsAsFactors = FALSE)
gene_names <- first_file$Gene

count_matrix <- matrix(0, nrow = length(gene_names), ncol = length(count_files))
rownames(count_matrix) <- gene_names
sample_names <- basename(count_files)
colnames(count_matrix) <- gsub("\\.txt\\.gz$", "", sample_names)

for (i in seq_along(count_files)) {
  data <- read.delim(count_files[i], header = TRUE, stringsAsFactors = FALSE)
  count_matrix[, i] <- data$Counts
  if (i %% 10 == 0) cat("  Processed", i, "files\n")
}
cat("Count matrix:", nrow(count_matrix), "genes x", ncol(count_matrix), "samples\n")

cat("[2/10] Creating sample metadata...\n")

sample_info <- data.frame(
  sample_id = colnames(count_matrix),
  stringsAsFactors = FALSE
)

sample_info$tissue <- ifelse(grepl("Retinal", sample_names), "Retina", "Endothelial")
sample_info$condition <- ifelse(grepl("Diabetic", sample_names), "Diabetic", "Sham")
sample_info$time_point <- ifelse(grepl("1m", sample_names), "1m",
                                  ifelse(grepl("3m", sample_names), "3m", "6m"))
sample_info$group <- paste(sample_info$tissue, sample_info$condition, sample_info$time_point, sep = "_")

sample_info$condition <- factor(sample_info$condition, levels = c("Sham", "Diabetic"))
sample_info$tissue <- factor(sample_info$tissue, levels = c("Retina", "Endothelial"))
sample_info$time_point <- factor(sample_info$time_point, levels = c("1m", "3m", "6m"))
rownames(sample_info) <- sample_info$sample_id

print(table(sample_info$group))

cat("[3/10] Gene ID annotation (ENSEMBL -> SYMBOL)...\n")

all_ensembl <- rownames(count_matrix)
mapping <- AnnotationDbi::select(org.Mm.eg.db,
                                  keys = all_ensembl,
                                  columns = c("SYMBOL", "ENTREZID", "GENENAME"),
                                  keytype = "ENSEMBL")
mapping <- mapping[!duplicated(mapping$ENSEMBL), ]

missing <- setdiff(all_ensembl, mapping$ENSEMBL)
if (length(missing) > 0) {
  missing_df <- data.frame(ENSEMBL = missing, SYMBOL = NA, ENTREZID = NA, GENENAME = NA,
                            stringsAsFactors = FALSE)
  mapping <- rbind(mapping, missing_df)
}
mapping <- mapping[match(all_ensembl, mapping$ENSEMBL), ]
cat("Genes with SYMBOL:", sum(!is.na(mapping$SYMBOL)), "/", nrow(mapping), "\n")

cat("[4/10] Quality control - filtering low-expression genes...\n")

keep <- rowSums(count_matrix >= 10) >= 3
filtered_counts <- count_matrix[keep, ]
cat("Genes before filtering:", nrow(count_matrix), "\n")
cat("Genes after filtering:", nrow(filtered_counts), "\n")

cat("[5/10] Creating DESeq2 object...\n")

dds <- DESeqDataSetFromMatrix(
  countData = filtered_counts,
  colData = sample_info,
  design = ~ tissue + condition + time_point
)
dds <- dds[rowSums(counts(dds)) > 0, ]

cat("[6/10] DESeq2 normalization...\n")

dds <- estimateSizeFactors(dds)
normalized_counts <- counts(dds, normalized = TRUE)
log2_counts <- log2(normalized_counts + 1)

cat("[7/10] PCA visualization...\n")

var_genes <- order(matrixStats::rowVars(log2_counts), decreasing = TRUE)[1:500]
pca_data <- t(log2_counts[var_genes, ])
pca_result <- prcomp(pca_data, scale. = TRUE)
var_explained <- pca_result$sdev^2 / sum(pca_result$sdev^2) * 100

png(file.path(FIGURES_DIR, "01_pca_condition.png"), width = 800, height = 700, res = 150)
par(mar = c(5, 5, 4, 2))
colors <- ifelse(sample_info$condition == "Sham", "#4DBBD5", "#E64B35")
plot(pca_result$x[, 1], pca_result$x[, 2], col = colors, pch = 20, cex = 2,
     xlab = paste0("PC1 (", round(var_explained[1], 1), "%)"),
     ylab = paste0("PC2 (", round(var_explained[2], 1), "%)"),
     main = "PCA by Condition")
legend("topright", legend = c("Sham", "Diabetic"), col = c("#4DBBD5", "#E64B35"), pch = 20, pt.cex = 2)
dev.off()

png(file.path(FIGURES_DIR, "01_pca_tissue.png"), width = 800, height = 700, res = 150)
par(mar = c(5, 5, 4, 2))
colors <- ifelse(sample_info$tissue == "Retina", "#00A087", "#3C5488")
plot(pca_result$x[, 1], pca_result$x[, 2], col = colors, pch = 20, cex = 2,
     xlab = paste0("PC1 (", round(var_explained[1], 1), "%)"),
     ylab = paste0("PC2 (", round(var_explained[2], 1), "%)"),
     main = "PCA by Tissue")
legend("topright", legend = c("Retina", "Endothelial"), col = c("#00A087", "#3C5488"), pch = 20, pt.cex = 2)
dev.off()

png(file.path(FIGURES_DIR, "01_pca_time.png"), width = 800, height = 700, res = 150)
par(mar = c(5, 5, 4, 2))
time_colors <- c("1m" = "#4DBBD5", "3m" = "#E64B35", "6m" = "#00A087")
colors <- time_colors[as.character(sample_info$time_point)]
plot(pca_result$x[, 1], pca_result$x[, 2], col = colors, pch = 20, cex = 2,
     xlab = paste0("PC1 (", round(var_explained[1], 1), "%)"),
     ylab = paste0("PC2 (", round(var_explained[2], 1), "%)"),
     main = "PCA by Time Point")
legend("topright", legend = names(time_colors), col = time_colors, pch = 20, pt.cex = 2)
dev.off()

pca_df <- data.frame(
  sample_id = rownames(pca_result$x), PC1 = pca_result$x[, 1], PC2 = pca_result$x[, 2],
  PC3 = pca_result$x[, 3], condition = sample_info$condition,
  tissue = sample_info$tissue, time_point = sample_info$time_point,
  stringsAsFactors = FALSE
)

cat("[8/10] Sample correlation heatmap...\n")

cor_matrix <- cor(log2_counts)
annotation_col <- sample_info[, c("condition", "tissue", "time_point")]
ann_colors <- list(
  condition = c("Sham" = "#4DBBD5", "Diabetic" = "#E64B35"),
  tissue = c("Retina" = "#00A087", "Endothelial" = "#3C5488"),
  time_point = c("1m" = "#F39B7F", "3m" = "#8491B4", "6m" = "#91D1C2")
)

png(file.path(FIGURES_DIR, "01_sample_correlation.png"), width = 900, height = 800, res = 150)
pheatmap(cor_matrix, annotation_col = annotation_col, annotation_row = annotation_col,
         annotation_colors = ann_colors, show_rownames = FALSE, show_colnames = FALSE,
         main = "Sample Correlation Matrix")
dev.off()

cat("[9/10] RLE plot...\n")

median_expr <- apply(log2_counts, 1, median)
rle <- log2_counts - median_expr

png(file.path(FIGURES_DIR, "01_rle_plot.png"), width = 1200, height = 600, res = 150)
short_names <- gsub("_S[0-9]+$", "", colnames(log2_counts))
par(mar = c(12, 5, 4, 2))
boxplot(rle, las = 2, cex.axis = 0.55, main = "Relative Log Expression (RLE) Plot",
        ylab = "RLE", outline = FALSE,
        names = short_names,
        col = ifelse(sample_info$condition == "Sham", "#4DBBD5", "#E64B35"))
abline(h = 0, col = "red", lty = 2)
dev.off()

rle_iqr <- apply(rle, 2, IQR)
rle_median <- apply(rle, 2, median)
rle_summary <- data.frame(
  sample_id = colnames(log2_counts), rle_median = rle_median, rle_iqr = rle_iqr,
  condition = sample_info$condition, tissue = sample_info$tissue,
  time_point = sample_info$time_point, stringsAsFactors = FALSE
)
cat("RLE median range:", round(min(rle_median), 3), "to", round(max(rle_median), 3), "\n")
cat("RLE IQR range:", round(min(rle_iqr), 3), "to", round(max(rle_iqr), 3), "\n")

cat("[10/10] Saving results...\n")

saveRDS(dds, file.path(RESULTS_DIR, "01_deseq2_object.rds"))
saveRDS(normalized_counts, file.path(RESULTS_DIR, "01_normalized_counts.rds"))
saveRDS(log2_counts, file.path(RESULTS_DIR, "01_log2_counts.rds"))
write.csv(sample_info, file.path(RESULTS_DIR, "01_sample_info.csv"), row.names = FALSE)
write.csv(mapping, file.path(RESULTS_DIR, "01_gene_id_mapping.csv"), row.names = FALSE)
write.csv(pca_df, file.path(RESULTS_DIR, "01_pca_results.csv"), row.names = FALSE)
write.csv(rle_summary, file.path(RESULTS_DIR, "01_rle_summary.csv"), row.names = FALSE)

cat("=============================================================\n")
cat("Bulk preprocessing complete!\n")
cat("Results:", RESULTS_DIR, "\n")
cat("=============================================================\n")

capture.output(sessionInfo(), file = _si_f)
message("sessionInfo written to ", _si_f)
