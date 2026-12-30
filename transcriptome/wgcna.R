PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", normalizePath(getwd()))

suppressPackageStartupMessages({
  library(WGCNA)
  library(org.Mm.eg.db)
})

set.seed(42)
allowWGCNAThreads()

INPUT_DIR <- file.path(PROJECT_ROOT, "3_Results", "2_Transcriptome_Analysis", "01_bulk_preprocess")
RESULTS_DIR <- file.path(PROJECT_ROOT, "3_Results", "2_Transcriptome_Analysis", "05_wgcna")
FIGURES_DIR <- file.path(PROJECT_ROOT, "4_Figures", "2_Transcriptome_Analysis", "05_wgcna")
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

cat("=============================================================\n")
cat("WGCNA Co-expression Network Analysis\n")
cat("=============================================================\n")

cat("[1/9] Loading expression data...\n")

log2_counts <- readRDS(file.path(INPUT_DIR, "01_log2_counts.rds"))
sample_info <- read.csv(file.path(INPUT_DIR, "01_sample_info.csv"), stringsAsFactors = FALSE)
sample_info <- sample_info[match(colnames(log2_counts), sample_info$sample_id), ]

datExpr <- t(log2_counts)
cat("Samples:", nrow(datExpr), "Genes:", ncol(datExpr), "\n")

cat("[2/9] Filtering low-variance genes (top 5000)...\n")

var_genes <- order(apply(datExpr, 2, var), decreasing = TRUE)[1:5000]
datExpr <- datExpr[, var_genes]
cat("Filtered to", ncol(datExpr), "most variable genes\n")

gsg <- goodSamplesGenes(datExpr, verbose = 3)
if (!gsg$allOK) {
  datExpr <- datExpr[, gsg$goodGenes]
  cat("Removed", sum(!gsg$goodGenes), "genes failing WGCNA QC\n")
}

cat("[3/9] Selecting soft-thresholding power...\n")

powers <- c(1:10, seq(12, 20, 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)

png(file.path(FIGURES_DIR, "05_soft_threshold.png"), width = 1000, height = 500, res = 150)
par(mfrow = c(1, 2))
plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     xlab = "Soft Threshold (power)", ylab = expression(Scale~Free~Topology~(R^2)),
     type = "n", main = "Scale Independence")
text(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     labels = powers, cex = 0.9, col = "red")
abline(h = 0.90, col = "red", lty = 2)

plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     type = "n", main = "Mean Connectivity")
text(sft$fitIndices[, 1], sft$fitIndices[, 5], labels = powers, cex = 0.9, col = "red")
dev.off()

softPower <- ifelse(is.na(sft$powerEstimate), 6, sft$powerEstimate)
cat("Selected soft threshold power:", softPower, "\n")

cat("[4/9] Building adjacency and TOM...\n")

adjacency <- adjacency(datExpr, power = softPower)
TOM <- TOMsimilarity(adjacency)
dissTOM <- 1 - TOM

cat("[5/9] Module detection (dynamic tree cut)...\n")

geneTree <- hclust(as.dist(dissTOM), method = "average")
dynamicMods <- cutreeDynamic(dendro = geneTree, distM = dissTOM,
                              deepSplit = 2, pamRespectsDendro = FALSE, minClusterSize = 30)
dynamicColors <- labels2colors(dynamicMods)

cat("Modules detected:", length(unique(dynamicColors)), "\n")
cat("Module sizes:\n")
print(table(dynamicColors))

png(file.path(FIGURES_DIR, "05_dendrogram.png"), width = 1200, height = 400, res = 150)
plotDendroAndColors(geneTree, dynamicColors, "Dynamic Tree Cut",
                    dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05)
dev.off()

cat("[6/9] Calculating module eigengenes and module-trait correlations...\n")

MEList <- moduleEigengenes(datExpr, colors = dynamicColors)
MEs <- MEList$eigengenes

traits <- data.frame(
  Diabetic = ifelse(sample_info$condition == "Diabetic", 1, 0),
  Retina = ifelse(sample_info$tissue == "Retina", 1, 0),
  Time3m = ifelse(sample_info$time_point == "3m", 1, 0),
  Time6m = ifelse(sample_info$time_point == "6m", 1, 0)
)

moduleTraitCor <- cor(MEs, traits, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples = nrow(datExpr))

png(file.path(FIGURES_DIR, "05_module_trait_heatmap.png"), width = 800, height = 600, res = 150)
par(mar = c(6, 10, 3, 1))
labeledHeatmap(Matrix = moduleTraitCor, xLabels = colnames(traits),
               yLabels = names(MEs), ySymbols = names(MEs),
               colorLabels = FALSE, colors = blueWhiteRed(50),
               textMatrix = signif(moduleTraitPvalue, 2),
               setStdMargins = FALSE, cex.text = 0.7, zlim = c(-1, 1),
               main = "Module-Trait Relationships")
dev.off()

write.csv(moduleTraitCor, file.path(RESULTS_DIR, "05_module_trait_correlation.csv"))
write.csv(moduleTraitPvalue, file.path(RESULTS_DIR, "05_module_trait_pvalue.csv"))

cat("[7/9] Identifying DR-related modules and hub genes...\n")

dr_modules <- names(which(abs(moduleTraitCor[, "Diabetic"]) > 0.3 & moduleTraitPvalue[, "Diabetic"] < 0.05))
if (length(dr_modules) == 0) {
  dr_modules <- names(which(abs(moduleTraitCor[, "Diabetic"]) == max(abs(moduleTraitCor[, "Diabetic"]))))
  cat("No modules with cor>0.3 & p<0.05. Using top module:", dr_modules, "\n")
}
cat("DR-related modules:", paste(dr_modules, collapse = ", "), "\n")

geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples = nrow(datExpr)))

hub_genes <- list()
for (mod in dr_modules) {
  mod_color <- gsub("ME", "", mod)
  if (mod_color == "grey") next

  inModule <- which(dynamicColors == mod_color)
  modGenes <- colnames(datExpr)[inModule]

  me_vec <- as.numeric(MEs[, mod])
  names(me_vec) <- rownames(MEs)

  common_genes <- intersect(modGenes, colnames(datExpr))
  if (length(common_genes) == 0) {
    cat("    No genes found for module", mod_color, "\n")
    next
  }

  kME_vec <- sapply(common_genes, function(g) cor(datExpr[, g], MEs[, mod], use = "p"))
  kME_vec <- sort(kME_vec, decreasing = TRUE)

  top_hubs <- names(kME_vec[kME_vec > 0.8])[1:min(50, sum(kME_vec > 0.8))]
  if (length(top_hubs) == 0) top_hubs <- names(kME_vec)[1:min(20, length(kME_vec))]

  gene_symbols <- mapIds(org.Mm.eg.db, keys = top_hubs, column = "SYMBOL",
                          keytype = "ENSEMBL", multiVals = "first")
  gene_symbols[is.na(gene_symbols)] <- top_hubs[is.na(gene_symbols)]

  hub_df <- data.frame(
    ensembl = top_hubs, gene_symbol = gene_symbols, kME = kME_vec[top_hubs],
    module = mod_color, stringsAsFactors = FALSE
  )
  hub_genes[[mod_color]] <- hub_df
  write.csv(hub_df, file.path(RESULTS_DIR, paste0("05_hub_genes_", mod_color, ".csv")), row.names = FALSE)
  cat("  Module", mod_color, ":", length(modGenes), "genes,", length(top_hubs), "hub genes\n")
}

all_hubs <- do.call(rbind, hub_genes)
write.csv(all_hubs, file.path(RESULTS_DIR, "05_hub_genes_all.csv"), row.names = FALSE)

cat("[8/9] Functional enrichment of DR-related modules...\n")

if (requireNamespace("clusterProfiler", quietly = TRUE)) {
  library(clusterProfiler)

  for (mod_color in names(hub_genes)) {
    mod_genes <- colnames(datExpr)[dynamicColors == mod_color]
    symbols <- mapIds(org.Mm.eg.db, keys = mod_genes, column = "SYMBOL",
                       keytype = "ENSEMBL", multiVals = "first")
    symbols <- symbols[!is.na(symbols)]
    symbols <- symbols[!grepl("^Gm[0-9]", symbols)]

    cat("  Module", mod_color, ":", length(mod_genes), "genes,", length(symbols), "with SYMBOL (filtered)\n")

    if (length(symbols) < 5) {
      cat("  Module", mod_color, "skipped: too few mapped genes\n")
      next
    }

    tryCatch({
      ego <- enrichGO(gene = symbols,
                      OrgDb = org.Mm.eg.db, keyType = "SYMBOL",
                      ont = "BP", pvalueCutoff = 0.05, qvalueCutoff = 0.2,
                      minGSSize = 5, maxGSSize = 500, readable = TRUE)
      n_terms <- nrow(as.data.frame(ego))
      cat("    Module", mod_color, "GO terms:", n_terms, "\n")
      if (n_terms == 0) {
        ego_relax <- enrichGO(gene = symbols,
                              OrgDb = org.Mm.eg.db, keyType = "SYMBOL",
                              ont = "BP", pvalueCutoff = 0.1, qvalueCutoff = 0.5,
                              minGSSize = 5, maxGSSize = 500, readable = TRUE)
        n_terms_relax <- nrow(as.data.frame(ego_relax))
        cat("    Module", mod_color, "GO terms (relaxed):", n_terms_relax, "\n")
        if (n_terms_relax > 0) ego <- ego_relax
      }
      write.csv(as.data.frame(ego), file.path(RESULTS_DIR, paste0("05_enrichment_", mod_color, ".csv")))
    }, error = function(e) {
      cat("  Module", mod_color, "enrichGO failed:", conditionMessage(e), "\n")
      NULL
    })
  }
}

cat("[9/9] Saving results...\n")

module_df <- data.frame(
  ensembl = colnames(datExpr), module = dynamicColors,
  gene_symbol = mapIds(org.Mm.eg.db, keys = colnames(datExpr), column = "SYMBOL",
                        keytype = "ENSEMBL", multiVals = "first"),
  stringsAsFactors = FALSE
)
write.csv(module_df, file.path(RESULTS_DIR, "05_module_assignments.csv"), row.names = FALSE)

saveRDS(list(MEs = MEs, geneTree = geneTree, dynamicColors = dynamicColors,
             moduleTraitCor = moduleTraitCor, moduleTraitPvalue = moduleTraitPvalue,
             softPower = softPower, hub_genes = hub_genes),
        file.path(RESULTS_DIR, "05_wgcna_results.rds"))

cat("=============================================================\n")
cat("WGCNA Analysis complete!\n")
cat("=============================================================\n")

capture.output(sessionInfo(), file = _si_f)
message("sessionInfo written to ", _si_f)
