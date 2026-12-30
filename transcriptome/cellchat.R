PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", normalizePath(getwd()))
suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(dplyr)
})
set.seed(42)
options(future.globals.maxSize = 4000 * 1024^2)

INPUT  <- file.path(PROJECT_ROOT, "3_Results/2_Transcriptome_Analysis/02_scrna_preprocess")
OUTPUT <- file.path(PROJECT_ROOT, "3_Results/2_Transcriptome_Analysis/07_cellchat")
dir.create(OUTPUT, showWarnings = FALSE, recursive = TRUE)

cat("CellChat analysis\n")

integrated <- readRDS(file.path(INPUT, "02_annotated_seurat.rds"))
integrated <- JoinLayers(integrated, assay = "RNA")
DefaultAssay(integrated) <- "RNA"

for (cond in c("Control", "Diabetic")) {
  cat("  Running CellChat for", cond, "...\n")
  cells <- colnames(integrated)[integrated$condition == cond]
  sub <- subset(integrated, cells = cells)

  data_input <- LayerData(sub, assay = "RNA", layer = "data")
  meta <- data.frame(cell_type = sub$cell_type, row.names = colnames(sub))

  cc <- createCellChat(object = data_input, meta = meta, group.by = "cell_type")
  cc@DB <- CellChatDB.mouse
  cc <- subsetData(cc)

  cc <- identifyOverExpressedGenes(cc, thresh.pc = 0, thresh.fc = 0, thresh.p = 0.05)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean", trim = 0.05)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)

  saveRDS(cc, file.path(OUTPUT, paste0("07_cellchat_", tolower(cond), ".rds")))
}

cat("  Merging for comparison...\n")
cc_ctrl <- readRDS(file.path(OUTPUT, "07_cellchat_control.rds"))
cc_diab <- readRDS(file.path(OUTPUT, "07_cellchat_diabetic.rds"))

cc_list <- list(Control = cc_ctrl, Diabetic = cc_diab)
cc_merged <- mergeCellChat(cc_list, add.names = names(cc_list))

summary_df <- data.frame(
  Condition = names(cc_list),
  Total_Interactions = sapply(cc_list, function(x) sum(x@net$count)),
  Num_Pathways = sapply(cc_list, function(x) length(unique(x@LR[["LRsig"]][["pathway_name"]])))
)
write.csv(summary_df, file.path(OUTPUT, "07_cellchat_comparison_summary.csv"), row.names = FALSE)

pw_ctrl <- unique(cc_ctrl@LR[["LRsig"]][["pathway_name"]])
pw_diab <- unique(cc_diab@LR[["LRsig"]][["pathway_name"]])
shared   <- intersect(pw_ctrl, pw_diab)
ctrl_only <- setdiff(pw_ctrl, pw_diab)
diab_only <- setdiff(pw_diab, pw_ctrl)

pathway_comp <- data.frame(
  Pathway = c(shared, ctrl_only, diab_only),
  Category = c(rep("Shared", length(shared)),
               rep("Control_only", length(ctrl_only)),
               rep("Diabetic_only", length(diab_only))),
  stringsAsFactors = FALSE
)
write.csv(pathway_comp, file.path(OUTPUT, "07_cellchat_pathway_comparison.csv"), row.names = FALSE)

prop_ctrl <- prop.table(table(cc_ctrl@meta$cell_type))
prop_diab <- prop.table(table(cc_diab@meta$cell_type))
all_ct <- sort(union(names(prop_ctrl), names(prop_diab)))
prop_changes <- data.frame(
  Cell_Type = all_ct,
  Control   = as.numeric(sapply(all_ct, function(x) ifelse(x %in% names(prop_ctrl), prop_ctrl[x], 0))),
  Diabetic  = as.numeric(sapply(all_ct, function(x) ifelse(x %in% names(prop_diab), prop_diab[x], 0))),
  Log2FC    = log2((as.numeric(sapply(all_ct, function(x) ifelse(x %in% names(prop_diab), prop_diab[x], 1e-6))) + 1e-6) /
                   (as.numeric(sapply(all_ct, function(x) ifelse(x %in% names(prop_ctrl), prop_ctrl[x], 1e-6))) + 1e-6)),
  stringsAsFactors = FALSE
)
write.csv(prop_changes, file.path(OUTPUT, "07_celltype_proportion_changes.csv"), row.names = FALSE)

saveRDS(cc_merged, file.path(OUTPUT, "07_cellchat_combined.rds"))
cat("Done.\n")

capture.output(sessionInfo(), file = _si_f)
message("sessionInfo written to ", _si_f)
