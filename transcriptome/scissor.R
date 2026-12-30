PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", normalizePath(getwd()))
suppressPackageStartupMessages({
  library(Seurat)
  library(LargeScissor)
  library(DESeq2)
  library(dplyr)
})
set.seed(42)

INPUT_SCRN  <- file.path(PROJECT_ROOT, "3_Results/2_Transcriptome_Analysis/02_scrna_preprocess")
INPUT_BULK  <- file.path(PROJECT_ROOT, "3_Results/2_Transcriptome_Analysis/01_bulk_preprocess")
OUTPUT <- file.path(PROJECT_ROOT, "3_Results/2_Transcriptome_Analysis/06_scissor")
dir.create(OUTPUT, showWarnings = FALSE, recursive = TRUE)

cat("=============================================================\n")
cat("Scissor: Phenotype-cell-type association\n")
cat("=============================================================\n")

cat("[1/5] Loading scRNA data...\n")
integrated <- readRDS(file.path(INPUT_SCRN, "02_annotated_seurat.rds"))
DefaultAssay(integrated) <- "RNA"

cat("[2/5] Preparing bulk Retina 3m phenotype...\n")
dds <- readRDS(file.path(INPUT_BULK, "01_deseq2_object.rds"))
cd <- as.data.frame(colData(dds))

bulk_samples <- cd[cd$tissue == "Retina" & cd$time_point == "3m", ]
cat(sprintf("  Retina 3m samples: %d (Sham=%d, Diabetic=%d)\n",
            nrow(bulk_samples),
            sum(bulk_samples$condition == "Sham"),
            sum(bulk_samples$condition == "Diabetic")))

bulk_counts <- counts(dds, normalized = TRUE)[, rownames(bulk_samples)]
phenotype <- ifelse(bulk_samples$condition == "Diabetic", 1, 0)
names(phenotype) <- rownames(bulk_samples)

cat("[3/5] Running Scissor...\n")

mapping <- read.csv(file.path(INPUT_BULK, "01_gene_id_mapping.csv"), stringsAsFactors = FALSE)
ens2sym <- setNames(mapping$SYMBOL, mapping$ENSEMBL)
bulk_counts_symbol <- as.matrix(bulk_counts)
rownames(bulk_counts_symbol) <- ens2sym[rownames(bulk_counts_symbol)]
bulk_counts_symbol <- bulk_counts_symbol[!is.na(rownames(bulk_counts_symbol)), ]
bulk_counts_symbol <- bulk_counts_symbol[rownames(bulk_counts_symbol) != "", ]
if (any(duplicated(rownames(bulk_counts_symbol)))) {
  dup_genes <- unique(rownames(bulk_counts_symbol)[duplicated(rownames(bulk_counts_symbol))])
  for (g in dup_genes) {
    rows <- which(rownames(bulk_counts_symbol) == g)
    bulk_counts_symbol[rows[1], ] <- colMeans(bulk_counts_symbol[rows, , drop = FALSE])
  }
  bulk_counts_symbol <- bulk_counts_symbol[!duplicated(rownames(bulk_counts_symbol)), ]
}

integrated_rna <- JoinLayers(integrated, assay = "RNA")
DefaultAssay(integrated_rna) <- "RNA"

integrated_rna <- FindVariableFeatures(integrated_rna, nfeatures = 2000, verbose = FALSE)
integrated_rna <- ScaleData(integrated_rna, verbose = FALSE)
integrated_rna <- RunPCA(integrated_rna, features = VariableFeatures(integrated_rna), verbose = FALSE)
integrated_rna <- FindNeighbors(integrated_rna, dims = 1:15, verbose = FALSE)
integrated_rna$cell_type <- integrated$cell_type
cat("  RNA assay ready:", ncol(integrated_rna), "cells, RNA graph:",
    !is.null(integrated_rna@graphs$RNA_snn), "\n")

result <- Scissor(bulk_dataset = bulk_counts_symbol,
        sc_dataset = integrated_rna,
        phenotype = phenotype,
        family = "binomial",
        alpha = 0.005,
        cutoff = 0.2)

saveRDS(result, file.path(OUTPUT, "06_scissor_result.rds"))
saveRDS(integrated, file.path(OUTPUT, "06_scissor_seurat.rds"))
scissor_pos <- colnames(integrated_rna) %in% result$Scissor_pos
cat(sprintf("  Scissor+ cells: %d\n", sum(scissor_pos)))
cat(sprintf("  Scissor- cells: %d\n", sum(!scissor_pos)))

cat("[4/5] Computing per-cell-type enrichment & DE...\n")

cell_types <- unique(integrated$cell_type)
enrich_list <- lapply(cell_types, function(ct) {
  idx <- which(integrated$cell_type == ct)
  n_scissor_pos <- sum(scissor_pos[idx])
  n_total <- length(idx)
  data.frame(
    cell_type = ct,
    enrichment_pct = ifelse(n_total > 0, n_scissor_pos / n_total * 100, 0),
    stringsAsFactors = FALSE
  )
})
enrich_df <- do.call(rbind, enrich_list)
enrich_df <- enrich_df[order(-enrich_df$enrichment_pct), ]
print(enrich_df)
write.csv(enrich_df, file.path(OUTPUT, "06_scissor_celltype_enrichment.csv"), row.names = FALSE)

integrated_rna$scissor <- ifelse(scissor_pos, "Scissor_pos", "Scissor_neg")
integrated_rna$cell_type <- integrated$cell_type
Idents(integrated_rna) <- "cell_type"
for (ct in cell_types) {
  cat("  DE:", ct, "...\n")
  tryCatch({
    sub <- subset(integrated_rna, idents = ct)
    if (length(unique(sub$scissor)) < 2 || min(table(sub$scissor)) < 3) {
      cat("    SKIP: insufficient cells in one group\n")
      next
    }
    Idents(sub) <- "scissor"
    de <- FindMarkers(sub, ident.1 = "Scissor_pos", ident.2 = "Scissor_neg",
                      assay = "RNA", logfc.threshold = 0, min.pct = 0, verbose = FALSE)
    de <- de[order(de$p_val), ]
    de_out <- data.frame(
      gene = rownames(de), p_val = de$p_val, avg_log2FC = de$avg_log2FC,
      pct.1 = de$pct.1, pct.2 = de$pct.2, p_val_adj = de$p_val_adj,
      cell_type = ct, stringsAsFactors = FALSE
    )
    write.csv(de_out, file.path(OUTPUT, paste0("06_scissor_de_", ct, ".csv")),
              row.names = FALSE)
  }, error = function(e) cat("    SKIP:", e$message, "\n"))
}

cat("=============================================================\n")
cat("Scissor complete.\n")
cat("=============================================================\n")

capture.output(sessionInfo(), file = _si_f)
message("sessionInfo written to ", _si_f)
