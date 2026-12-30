PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", normalizePath(getwd()))

suppressPackageStartupMessages({
  library(ggplot2)
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(enrichplot)
  library(msigdbr)
})

set.seed(42)

INPUT_DIR <- file.path(PROJECT_ROOT, "3_Results", "2_Transcriptome_Analysis", "03_bulk_de")
RESULTS_DIR <- file.path(PROJECT_ROOT, "3_Results", "2_Transcriptome_Analysis", "06_enrichment")
FIGURES_DIR <- file.path(PROJECT_ROOT, "4_Figures", "2_Transcriptome_Analysis", "06_enrichment")
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

cat("=============================================================\n")
cat("Functional Enrichment Analysis (GO + KEGG + Hallmark)\n")
cat("=============================================================\n")

cat("[1/8] Loading DEGs...\n")

res_full <- read.csv(file.path(INPUT_DIR, "03_de_fullmodel.csv"), stringsAsFactors = FALSE)
background_genes <- res_full$gene[!is.na(res_full$pvalue)]
de_genes <- res_full$gene[res_full$padj < 0.05 & abs(res_full$log2FoldChange) > 0.5 & !is.na(res_full$padj)]
cat("Background:", length(background_genes), "| DE:", length(de_genes), "\n")

cat("[2/8] ID conversion (ENSEMBL -> ENTREZID)...\n")

de_entrez <- bitr(de_genes, fromType = "ENSEMBL", toType = c("ENTREZID", "SYMBOL"), OrgDb = org.Mm.eg.db)
bg_entrez <- bitr(background_genes, fromType = "ENSEMBL", toType = c("ENTREZID", "SYMBOL"), OrgDb = org.Mm.eg.db)

geneList <- res_full$log2FoldChange
names(geneList) <- res_full$gene
geneList <- sort(geneList[!is.na(geneList)], decreasing = TRUE)

gsea_df <- bitr(names(geneList), fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
gsea_df$logFC <- geneList[gsea_df$ENSEMBL]
gsea_df <- gsea_df[order(abs(gsea_df$logFC), decreasing = TRUE), ]
gsea_df <- gsea_df[!duplicated(gsea_df$ENTREZID), ]
geneList_entrez <- gsea_df$logFC
names(geneList_entrez) <- gsea_df$ENTREZID
geneList_entrez <- sort(geneList_entrez, decreasing = TRUE)

cat("[3/8] ORA: GO BP...\n")

ego <- enrichGO(gene = de_entrez$ENTREZID, universe = bg_entrez$ENTREZID,
                OrgDb = org.Mm.eg.db, keyType = "ENTREZID", ont = "BP",
                pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 0.2,
                minGSSize = 10, maxGSSize = 500, readable = TRUE)
write.csv(as.data.frame(ego), file.path(RESULTS_DIR, "06_ora_go_bp.csv"))
cat("GO BP terms:", nrow(as.data.frame(ego)), "\n")

cat("[4/8] ORA: KEGG...\n")

ekegg <- tryCatch(
  enrichKEGG(gene = de_entrez$ENTREZID, organism = "mmu", keyType = "kegg",
              pvalueCutoff = 0.05, pAdjustMethod = "BH", minGSSize = 10, maxGSSize = 500),
  error = function(e) {
    cat("KEGG enrichment failed:", conditionMessage(e), "\n")
    tryCatch({
      cat("Using msigdbr KEGG as fallback...\n")
      kegg_genes <- msigdbr(species = "Mus musculus", collection = "C2", subcollection = "CP:KEGG")
      de_ensembl_in_kegg <- intersect(de_genes, unique(kegg_genes$ensembl_gene))
      bg_ensembl_in_kegg <- intersect(background_genes, unique(kegg_genes$ensembl_gene))
      if (length(de_ensembl_in_kegg) > 5) {
        enricher(de_ensembl_in_kegg, universe = bg_ensembl_in_kegg,
                 TERM2GENE = kegg_genes[, c("gs_name", "ensembl_gene")],
                 pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 0.2,
                 minGSSize = 5, maxGSSize = 500)
      } else {
        NULL
      }
    }, error = function(e2) {
      cat("msigdbr KEGG also failed:", conditionMessage(e2), "\n")
      NULL
    })
  }
)
if (!is.null(ekegg)) {
  write.csv(as.data.frame(ekegg), file.path(RESULTS_DIR, "06_ora_kegg.csv"))
  cat("KEGG pathways:", nrow(as.data.frame(ekegg)), "\n")
} else {
  cat("No KEGG results.\n")
}

cat("[5/8] ORA: MSigDB Hallmark...\n")

ehallmark <- tryCatch({
  hallmark_genes <- msigdbr(species = "Mus musculus", collection = "H")
  hallmark_genes <- hallmark_genes[!is.na(hallmark_genes$ensembl_gene), ]
  hallmark_list <- split(hallmark_genes$ensembl_gene, hallmark_genes$gs_name)

  de_ensembl_in_hallmark <- intersect(de_genes, unique(hallmark_genes$ensembl_gene))
  bg_ensembl_in_hallmark <- intersect(background_genes, unique(hallmark_genes$ensembl_gene))

  if (length(de_ensembl_in_hallmark) > 0) {
    enricher(de_ensembl_in_hallmark, universe = bg_ensembl_in_hallmark,
             TERM2GENE = hallmark_genes[, c("gs_name", "ensembl_gene")],
             pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 0.2,
             minGSSize = 5, maxGSSize = 500)
  } else {
    NULL
  }
}, error = function(e) {
  cat("msigdbr Hallmark failed:", conditionMessage(e), "\n")
  cache_path <- file.path(PROJECT_ROOT, "2_Data", "msigdb", "msigdb_hallmark_mouse.rds")
  if (file.exists(cache_path)) {
    cat("  Loading from local cache:", cache_path, "\n")
    hallmark_genes <- readRDS(cache_path)
    hallmark_genes <- hallmark_genes[!is.na(hallmark_genes$ensembl_gene), ]
    de_ensembl_in_hallmark <- intersect(de_genes, unique(hallmark_genes$ensembl_gene))
    bg_ensembl_in_hallmark <- intersect(background_genes, unique(hallmark_genes$ensembl_gene))
    if (length(de_ensembl_in_hallmark) > 0) {
      enricher(de_ensembl_in_hallmark, universe = bg_ensembl_in_hallmark,
               TERM2GENE = hallmark_genes[, c("gs_name", "ensembl_gene")],
               pvalueCutoff = 0.05, pAdjustMethod = "BH", qvalueCutoff = 0.2,
               minGSSize = 5, maxGSSize = 500)
    } else {
      NULL
    }
  } else {
    cat("  Local cache not found either.\n")
    NULL
  }
})

if (!is.null(ehallmark) && !inherits(ehallmark, "try-error")) {
  write.csv(as.data.frame(ehallmark), file.path(RESULTS_DIR, "06_ora_hallmark.csv"))
  cat("Hallmark terms:", nrow(as.data.frame(ehallmark)), "\n")
} else {
  cat("No Hallmark results.\n")
}

cat("[6/8] GSEA: GO BP + KEGG...\n")

gseGO_result <- tryCatch(
  gseGO(geneList = geneList_entrez, OrgDb = org.Mm.eg.db, ont = "BP",
        keyType = "ENTREZID", nPerm = 1000, minGSSize = 10, maxGSSize = 500,
        pvalueCutoff = 0.05, pAdjustMethod = "BH", verbose = TRUE, seed = TRUE, by = "fgsea"),
  error = function(e) {
    cat("GSEA GO BP failed:", conditionMessage(e), "\n")
    NULL
  }
)
if (!is.null(gseGO_result)) {
  write.csv(as.data.frame(gseGO_result), file.path(RESULTS_DIR, "06_gsea_go_bp.csv"))
} else {
  cat("No GSEA GO BP results.\n")
}

gseKEGG_result <- tryCatch(
  gseKEGG(geneList = geneList_entrez, organism = "mmu", nPerm = 1000,
           minGSSize = 10, maxGSSize = 500, pvalueCutoff = 1, pAdjustMethod = "BH"),
  error = function(e) {
    cat("GSEA KEGG failed:", conditionMessage(e), "\n")
    NULL
  }
)
if (!is.null(gseKEGG_result)) {
  write.csv(as.data.frame(gseKEGG_result), file.path(RESULTS_DIR, "06_gsea_kegg.csv"))
} else {
  cat("No GSEA KEGG results.\n")
}

cat("[7/8] GSEA: MSigDB Hallmark...\n")

gsea_hallmark <- tryCatch({
  hallmark_entrez <- msigdbr(species = "Mus musculus", collection = "H")
  hallmark_entrez <- hallmark_entrez[!is.na(hallmark_entrez$entrez_gene), ]
  hallmark_entrez_list <- split(hallmark_entrez$entrez_gene, hallmark_entrez$gs_name)

  GSEA(geneList = geneList_entrez, TERM2GENE = hallmark_entrez[, c("gs_name", "entrez_gene")],
       nPerm = 1000, minGSSize = 5, maxGSSize = 500,
       pvalueCutoff = 0.05, pAdjustMethod = "BH", verbose = FALSE, seed = TRUE, by = "fgsea")
}, error = function(e) {
  cat("GSEA Hallmark failed:", conditionMessage(e), "\n")
  NULL
})

if (!is.null(gsea_hallmark) && !inherits(gsea_hallmark, "try-error")) {
  write.csv(as.data.frame(gsea_hallmark), file.path(RESULTS_DIR, "06_gsea_hallmark.csv"))
  cat("Hallmark GSEA terms:", nrow(as.data.frame(gsea_hallmark)), "\n")
} else {
  cat("No Hallmark GSEA results.\n")
}

cat("[8/8] Visualization and summary...\n")

if (nrow(as.data.frame(ego)) > 0) {
  p <- dotplot(ego, showCategory = 15) + ggtitle("GO BP ORA - Top 15")
  ggsave(file.path(FIGURES_DIR, "06_ora_go_dotplot.png"), p, width = 10, height = 8, dpi = 150)
}

if (!is.null(ehallmark) && nrow(as.data.frame(ehallmark)) > 0) {
  p <- dotplot(ehallmark, showCategory = 15) + ggtitle("Hallmark ORA - Top 15")
  ggsave(file.path(FIGURES_DIR, "06_ora_hallmark_dotplot.png"), p, width = 10, height = 8, dpi = 150)
}

if (nrow(as.data.frame(gseGO_result)) >= 3) {
  p <- gseaplot2(gseGO_result, geneSetID = 1:3, pvalue_table = TRUE)
  ggsave(file.path(FIGURES_DIR, "06_gsea_go_plot.png"), p, width = 12, height = 8, dpi = 150)
}

summary_df <- data.frame(
  Analysis = c("ORA_GO_BP", "ORA_KEGG", "ORA_Hallmark", "GSEA_GO_BP", "GSEA_KEGG", "GSEA_Hallmark"),
  Significant_Terms = c(nrow(as.data.frame(ego)), nrow(as.data.frame(ekegg)),
                        ifelse(is.null(ehallmark), 0, nrow(as.data.frame(ehallmark))),
                        nrow(as.data.frame(gseGO_result)), nrow(as.data.frame(gseKEGG_result)),
                        nrow(as.data.frame(gsea_hallmark)))
)
write.csv(summary_df, file.path(RESULTS_DIR, "06_enrichment_summary.csv"))

cat("=============================================================\n")
cat("Enrichment Analysis complete!\n")
cat("=============================================================\n")

capture.output(sessionInfo(), file = _si_f)
message("sessionInfo written to ", _si_f)
