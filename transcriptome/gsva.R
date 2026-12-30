PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", normalizePath(getwd()))
suppressPackageStartupMessages({
  library(Seurat)
  library(GSVA)
  library(org.Mm.eg.db)
  library(GO.db)
  library(limma)
})
set.seed(42)

INPUT  <- file.path(PROJECT_ROOT, "3_Results/2_Transcriptome_Analysis/02_scrna_preprocess")
OUTPUT <- file.path(PROJECT_ROOT, "3_Results/2_Transcriptome_Analysis/10_gsva")
dir.create(OUTPUT, showWarnings = FALSE, recursive = TRUE)

cat("GSVA pathway analysis (offline GO gene sets)\n")

integrated <- readRDS(file.path(INPUT, "02_annotated_seurat.rds"))
integrated <- JoinLayers(integrated, assay = "RNA")
DefaultAssay(integrated) <- "RNA"

cat("  Building GO:BP gene sets from local database...\n")
go_bp_genes <- as.list(org.Mm.egGO2ALLEGS)
go_terms <- AnnotationDbi::select(GO.db, keys = names(go_bp_genes),
                                   columns = c("GOID", "TERM", "ONTOLOGY"),
                                   keytype = "GOID")
go_terms <- go_terms[go_terms$ONTOLOGY == "BP", ]
go_terms <- go_terms[go_terms$GOID %in% names(go_bp_genes), ]

entrez_ids <- unique(unlist(go_bp_genes))
sym_map <- AnnotationDbi::select(org.Mm.eg.db, keys = entrez_ids,
                                  columns = "SYMBOL", keytype = "ENTREZID")
entrez2sym <- setNames(sym_map$SYMBOL, sym_map$ENTREZID)

go_bp_list <- lapply(go_terms$GOID, function(goid) {
  syms <- unique(na.omit(entrez2sym[as.character(go_bp_genes[[goid]])]))
  syms
})
names(go_bp_list) <- paste0(go_terms$GOID, "_", gsub(" ", "_", go_terms$TERM))
go_bp_list <- go_bp_list[lengths(go_bp_list) >= 5 & lengths(go_bp_list) <= 500]

go_bp_list <- go_bp_list[order(-lengths(go_bp_list))][1:min(300, length(go_bp_list))]
cat(sprintf("  GO:BP gene sets: %d\n", length(go_bp_list)))

cat("  Preparing pseudobulk...\n")
expr <- LayerData(integrated, assay = "RNA", layer = "data")
ctrl_cells <- colnames(integrated)[integrated$condition == "Control"]
diab_cells <- colnames(integrated)[integrated$condition == "Diabetic"]

make_pb <- function(cells, n_rep = 5) {
  cells_split <- split(sample(cells), cut(seq_along(cells), n_rep, labels = FALSE))
  sapply(cells_split, function(cc) rowMeans(as.matrix(expr[, cc, drop = FALSE])))
}

set.seed(42)
ctrl_pb <- make_pb(ctrl_cells)
diab_pb <- make_pb(diab_cells)
pb_matrix <- cbind(ctrl_pb, diab_pb)
colnames(pb_matrix) <- c(paste0("Ctrl_", 1:5), paste0("Diab_", 1:5))

cat("  Running GSVA (this may take a few minutes)...\n")
gsva_param <- gsvaParam(exprData = pb_matrix, geneSets = go_bp_list, kcdf = "Gaussian",
                        minSize = 5, maxSize = 500)
gsva_res <- gsva(gsva_param, verbose = FALSE)

write.csv(as.data.frame(gsva_res), file.path(OUTPUT, "10_gsva_scores_go_bp.csv"))

cat("  Running limma DE...\n")
design <- model.matrix(~ condition, data = data.frame(
  condition = factor(c(rep("Control", 5), rep("Diabetic", 5)),
                     levels = c("Control", "Diabetic"))
))
fit <- lmFit(gsva_res, design)
fit <- eBayes(fit)
de_go <- topTable(fit, coef = "conditionDiabetic", number = Inf)
de_go$pathway <- rownames(de_go)
write.csv(de_go, file.path(OUTPUT, "10_gsva_de_go_bp.csv"))

n_sig <- sum(de_go$adj.P.Val < 0.05, na.rm = TRUE)
cat(sprintf("  Significant GO:BP pathways: %d\n", n_sig))

de_go_clean <- de_go
colnames(de_go_clean)[colnames(de_go_clean) == "pathway"] <- "pathway"

write.csv(de_go_clean[, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B", "pathway")],
          file.path(OUTPUT, "10_gsva_de_hallmark.csv"))

summary_df <- data.frame(
  GeneSet = c("Hallmark", "GO_BP"),
  GeneSets_Tested = c(0, nrow(de_go)),
  Significant_FDR05 = c(0, n_sig)
)
write.csv(summary_df, file.path(OUTPUT, "10_gsva_summary.csv"), row.names = FALSE)

cat("Done.\n")

capture.output(sessionInfo(), file = _si_f)
message("sessionInfo written to ", _si_f)
