suppressPackageStartupMessages(library(Seurat))

root <- Sys.getenv("PROJECT_ROOT", getwd())
in_dir <- file.path(root, "3_Results", "2_Transcriptome_Analysis", "02_scrna_preprocess")
meta_dir <- Sys.getenv("SCRNA_META_DIR", in_dir)
dir.create(meta_dir, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS(file.path(in_dir, "02_annotated_seurat.rds"))
ct <- read.csv(file.path(in_dir, "02_cell_types.csv"), stringsAsFactors = FALSE)
coords <- Embeddings(obj, reduction = "umap")[, 1:2]
umap_df <- data.frame(
  cell = rownames(coords),
  umap_1 = coords[, 1],
  umap_2 = coords[, 2],
  stringsAsFactors = FALSE
)
umap_df <- umap_df[match(ct$cell, umap_df$cell), ]
stopifnot(!any(is.na(umap_df$cell)))
umap_df$cell_type <- ct$cell_type
umap_df$cell_type[umap_df$cell_type == "RGC"] <- "Unassigned"
umap_df$condition <- ct$condition
umap_df <- umap_df[, c("umap_1", "umap_2", "cell", "cell_type", "condition")]

annotated <- umap_df[umap_df$cell_type != "Unassigned", ]
tab <- as.data.frame(table(cell_type = annotated$cell_type, condition = annotated$condition))
colnames(tab)[3] <- "n"
mat <- reshape(tab, idvar = "cell_type", timevar = "condition", direction = "wide")
colnames(mat) <- c("cell_type", "Control_n", "Diabetic_n")
tot_c <- sum(mat$Control_n)
tot_d <- sum(mat$Diabetic_n)
prop <- data.frame(
  cell_type = mat$cell_type,
  Control = mat$Control_n / tot_c * 100,
  Diabetic = mat$Diabetic_n / tot_d * 100,
  log2FC_diab_vs_ctrl = log2((mat$Diabetic_n / tot_d) / (mat$Control_n / tot_c)),
  stringsAsFactors = FALSE
)

write.csv(umap_df, file.path(meta_dir, "cell_umap_metadata.csv"), row.names = FALSE)
write.csv(prop, file.path(meta_dir, "celltype_proportions_log2fc.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(meta_dir, "sessionInfo_metadata.txt"))
