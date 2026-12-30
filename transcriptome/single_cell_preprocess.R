PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", normalizePath(getwd()))

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

set.seed(42)
options(future.globals.maxSize = 8000 * 1024^2)

DATA_DIR <- file.path(PROJECT_ROOT, "2_Data", "3_GSE313176", "scRNA")
RESULTS_DIR <- file.path(PROJECT_ROOT, "3_Results", "2_Transcriptome_Analysis", "02_scrna_preprocess")
FIGURES_DIR <- file.path(PROJECT_ROOT, "4_Figures", "2_Transcriptome_Analysis", "02_scrna_preprocess")
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

cat("=============================================================\n")
cat("GSE313176 scRNA-seq Integration + Annotation\n")
cat("=============================================================\n")

cat("[1/12] Loading 10x Genomics data...\n")

w_dir <- file.path(DATA_DIR, "w_sample")
stz_dir <- file.path(DATA_DIR, "stz_sample")

w_counts <- ReadMtx(
  mtx = file.path(w_dir, "GSM9363367_W_matrix.mtx.gz"),
  features = file.path(w_dir, "GSM9363367_W_features.tsv.gz"),
  cells = file.path(w_dir, "GSM9363367_W_barcodes.tsv.gz")
)
stz_counts <- ReadMtx(
  mtx = file.path(stz_dir, "GSM9363368_STZ_matrix.mtx.gz"),
  features = file.path(stz_dir, "GSM9363368_STZ_features.tsv.gz"),
  cells = file.path(stz_dir, "GSM9363368_STZ_barcodes.tsv.gz")
)

cat("W group cells:", ncol(w_counts), "genes:", nrow(w_counts), "\n")
cat("STZ group cells:", ncol(stz_counts), "genes:", nrow(stz_counts), "\n")

cat("[2/12] Creating Seurat objects...\n")

w_seurat <- CreateSeuratObject(counts = w_counts, project = "W", min.cells = 3, min.features = 200)
stz_seurat <- CreateSeuratObject(counts = stz_counts, project = "STZ", min.cells = 3, min.features = 200)

w_seurat$condition <- "Control"
stz_seurat$condition <- "Diabetic"

rm(w_counts, stz_counts)
invisible(gc())

cat("[3/12] QC filtering...\n")

w_seurat[["percent.mt"]] <- PercentageFeatureSet(w_seurat, pattern = "^mt-")
stz_seurat[["percent.mt"]] <- PercentageFeatureSet(stz_seurat, pattern = "^mt-")

w_seurat <- subset(w_seurat, subset = nFeature_RNA > 200 & nFeature_RNA < 7500 &
                     nCount_RNA > 500 & percent.mt < 15)
stz_seurat <- subset(stz_seurat, subset = nFeature_RNA > 200 & nFeature_RNA < 7500 &
                       nCount_RNA > 500 & percent.mt < 15)

cat("W cells after QC:", ncol(w_seurat), "\n")
cat("STZ cells after QC:", ncol(stz_seurat), "\n")

cat("[4/12] Normalization and variable feature selection...\n")

w_seurat <- NormalizeData(w_seurat)
w_seurat <- FindVariableFeatures(w_seurat, selection.method = "vst", nfeatures = 2000)
stz_seurat <- NormalizeData(stz_seurat)
stz_seurat <- FindVariableFeatures(stz_seurat, selection.method = "vst", nfeatures = 2000)

cat("[5/12] Finding integration anchors (CCA)...\n")

features <- SelectIntegrationFeatures(object.list = list(w_seurat, stz_seurat))
anchors <- FindIntegrationAnchors(
  object.list = list(w_seurat, stz_seurat),
  anchor.features = features,
  dims = 1:20
)

rm(w_seurat, stz_seurat)
invisible(gc())

cat("[6/12] Integrating data...\n")

integrated <- IntegrateData(anchorset = anchors, dims = 1:20)
rm(anchors)
invisible(gc())

DefaultAssay(integrated) <- "integrated"
integrated <- ScaleData(integrated)
integrated <- RunPCA(integrated, npcs = 20)
integrated <- FindNeighbors(integrated, dims = 1:15)
integrated <- FindClusters(integrated, resolution = 0.8)
integrated <- RunUMAP(integrated, dims = 1:15)

cat("Clusters found:", length(unique(integrated$seurat_clusters)), "\n")
cat("Total cells:", ncol(integrated), "\n")

png(file.path(FIGURES_DIR, "02_umap_integrated_condition.png"), width = 900, height = 700, res = 150)
DimPlot(integrated, reduction = "umap", group.by = "condition", cols = c("#4DBBD5", "#E64B35"))
dev.off()

png(file.path(FIGURES_DIR, "02_umap_integrated_cluster.png"), width = 900, height = 700, res = 150)
DimPlot(integrated, reduction = "umap", group.by = "seurat_clusters", label = TRUE)
dev.off()

png(file.path(FIGURES_DIR, "02_umap_integrated_split.png"), width = 1200, height = 600, res = 150)
DimPlot(integrated, reduction = "umap", split.by = "condition", ncol = 2)
dev.off()

cat("[7/12] SingleR automatic annotation...\n")

USE_SINGLER <- as.logical(Sys.getenv("USE_SINGLER", "FALSE"))
has_singler <- USE_SINGLER && requireNamespace("SingleR", quietly = TRUE) && requireNamespace("celldex", quietly = TRUE)

if (has_singler) {
  library(SingleR)
  library(celldex)
  ref <- celldex::MouseRNAseqData()
  expr_mat <- tryCatch(
    as.matrix(GetAssayData(integrated, assay = "RNA", layer = "data")),
    error = function(e) {
      tryCatch(
        as.matrix(integrated[["RNA"]]@data),
        error = function(e2) as.matrix(LayerData(integrated, assay = "RNA", layer = "data"))
      )
    }
  )
  singler <- SingleR(test = expr_mat,
                     ref = ref, labels = ref$label.main)
  integrated$singler_label <- singler$labels
  cat("SingleR label distribution:\n")
  print(table(integrated$singler_label))
} else {
  cat("SingleR/celldex not available. Skipping SingleR annotation.\n")
  integrated$singler_label <- NA
}

cat("[8/12] Defining marker genes for mouse retina cell types...\n")

retina_markers <- list(
  Rods = c("Rho", "Gnat1", "Pde6g", "Nrl", "Sag", "Pde6b"),
  Cones = c("Opn1sw", "Opn1mw", "Opn1lw", "Gnat2", "Arr3", "Gnb3"),
  Bipolar = c("Vsx2", "Otx2", "Grm6", "Prkca", "Cabp5", "Isl1"),
  Amacrine = c("Pax6", "Tfap2a", "Tfap2b", "Gad1", "Slc6a9", "Gad2"),
  Horizontal = c("Calb1", "Lhx1", "Prox1", "Onecut1"),
  RGC = c("Rbpms", "Nefl", "Sncg", "Pou4f1", "Thy1", "Nefm"),
  Muller = c("Rlbp1", "Apoe", "Glul", "Vim", "Clu", "Aqp4"),
  Astrocyte = c("Gfap", "Aqp4", "S100b", "Aldh1l1"),
  Microglia = c("C1qa", "C1qb", "P2ry12", "Tmem119", "Cx3cr1"),
  Endothelial = c("Pecam1", "Cldn5", "Kdr", "Tie1", "Flt1"),
  Pericyte = c("Pdgfrb", "Des", "Acta2", "Rgs5", "Cspg4")
)

all_genes <- rownames(integrated[["RNA"]])
for (cell_type in names(retina_markers)) {
  found <- retina_markers[[cell_type]][retina_markers[[cell_type]] %in% all_genes]
  cat(cell_type, ":", length(found), "/", length(retina_markers[[cell_type]]), "markers found\n")
  retina_markers[[cell_type]] <- found
}

cat("[9/12] Scoring cell types with AddModuleScore...\n")

for (cell_type in names(retina_markers)) {
  if (length(retina_markers[[cell_type]]) > 0) {
    integrated <- AddModuleScore(
      integrated, features = list(retina_markers[[cell_type]]),
      name = cell_type, ctrl = 5
    )
  }
}

score_names <- paste0(names(retina_markers), "1")
score_names <- score_names[score_names %in% colnames(integrated@meta.data)]
scores_matrix <- as.matrix(integrated@meta.data[, score_names])
colnames(scores_matrix) <- gsub("1$", "", colnames(scores_matrix))

cluster_ids <- as.character(integrated$seurat_clusters)
scores_z <- scale(scores_matrix)
cluster_mean_z <- sapply(split(as.data.frame(scores_z), cluster_ids), colMeans)
cluster_to_label <- rownames(cluster_mean_z)[apply(cluster_mean_z, 2, which.max)]
names(cluster_to_label) <- colnames(cluster_mean_z)

for (ci in colnames(cluster_mean_z)) {
  top2 <- sort(cluster_mean_z[, ci], decreasing = TRUE)[1:2]
  if (top2[1] - top2[2] < 1) {
    cat(sprintf("WARNING: Cluster %s ambiguous: %s=%.3f vs %s=%.3f\n",
                ci, names(top2)[1], top2[1], names(top2)[2], top2[2]))
  }
}
cat("\nCluster -> Cell Type mapping:\n")
print(cluster_to_label)
integrated$module_score_label <- unname(cluster_to_label[cluster_ids])

cat("[10/12] Final cell_type = cluster-level marker-based annotation\n")

integrated$cell_type <- integrated$module_score_label

if (has_singler) {
  cat("\nSingleR labels retained as supplementary column 'singler_label'.\n")
  cat("Cross-tabulation (SingleR rows vs annotated cell_type columns):\n")
  cross_tab <- table(integrated$singler_label, integrated$cell_type)
  print(cross_tab)
  write.csv(as.data.frame.matrix(cross_tab),
            file.path(RESULTS_DIR, "02_annotation_cross_tab.csv"))
}

cat("[11/12] Generating annotation plots...\n")

png(file.path(FIGURES_DIR, "02_umap_celltype.png"), width = 1000, height = 800, res = 150)
DimPlot(integrated, reduction = "umap", group.by = "cell_type", label = TRUE, repel = TRUE) + NoLegend()
dev.off()

png(file.path(FIGURES_DIR, "02_umap_celltype_split.png"), width = 1200, height = 600, res = 150)
DimPlot(integrated, reduction = "umap", group.by = "cell_type", split.by = "condition", ncol = 2) + NoLegend()
dev.off()

all_markers <- unique(unlist(retina_markers))
all_markers <- all_markers[all_markers %in% rownames(integrated)]
if (length(all_markers) > 0) {
  png(file.path(FIGURES_DIR, "02_dotplot_markers.png"), width = 1200, height = 800, res = 150)
  DotPlot(integrated, features = all_markers, group.by = "cell_type") +
    RotatedAxis() + scale_color_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0)
  dev.off()
}

prop_table <- prop.table(table(integrated$cell_type, integrated$condition), margin = 2)
write.csv(as.data.frame(prop_table), file.path(RESULTS_DIR, "02_celltype_proportions.csv"))

png(file.path(FIGURES_DIR, "02_celltype_proportion_bar.png"), width = 800, height = 600, res = 150)
barplot(prop_table, col = rainbow(nrow(prop_table)), legend = rownames(prop_table),
        xlab = "Condition", ylab = "Proportion", main = "Cell Type Proportions")
dev.off()

cat("[12/12] Saving results...\n")

saveRDS(integrated, file.path(RESULTS_DIR, "02_annotated_seurat.rds"))

cell_type_df <- data.frame(
  cell = colnames(integrated), cluster = integrated$seurat_clusters,
  singler_label = if (has_singler) integrated$singler_label else NA,
  module_score_label = integrated$module_score_label,
  cell_type = integrated$cell_type, condition = integrated$condition,
  stringsAsFactors = FALSE
)
write.csv(cell_type_df, file.path(RESULTS_DIR, "02_cell_types.csv"), row.names = FALSE)

cat("=============================================================\n")
cat("scRNA-seq Integration + Annotation complete!\n")
cat("Results:", RESULTS_DIR, "\n")
cat("=============================================================\n")

capture.output(sessionInfo(), file = _si_f)
message("sessionInfo written to ", _si_f)
