suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
})

root   <- Sys.getenv("PROJECT_ROOT", path.expand("."))
outdir <- Sys.getenv("DECONV_OUT_DIR", file.path(getwd(), "deconv_out"))
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
set.seed(42)

proj <- file.path(root, "3_Results", "2_Transcriptome_Analysis", "01_bulk_preprocess")
if (!file.exists(file.path(proj, "01_deseq2_object.rds"))) {
  proj <- file.path(root, "3_Results", "3_GSE313176_Transcriptome", "01_bulk_preprocess")
}
frac_path <- Sys.getenv("DECONV_FRACTIONS_CSV", file.path(root, "3_Results", "3_GSE313176_Transcriptome", "05_deconvolution", "05_deconv_cell_fractions.csv"))

dds  <- readRDS(file.path(proj, "01_deseq2_object.rds"))
map  <- read.csv(file.path(proj, "01_gene_id_mapping.csv"), stringsAsFactors = FALSE)
frac <- read.csv(frac_path, check.names = FALSE, stringsAsFactors = FALSE)
rownames(frac) <- as.character(frac[[1]])
frac[[1]] <- NULL

sym_col <- match(TRUE, toupper(colnames(map)) %in% c("GENE_SYMBOL", "SYMBOL", "EXTERNAL_GENE_NAME"))
stopifnot(!is.na(sym_col))
sym <- setNames(as.character(map[[colnames(map)[sym_col]]]), as.character(map[[1]]))
bad <- is.na(sym) | sym == "" | sym == "NA"
sym[bad] <- names(sym)[bad]

cd  <- as.data.frame(colData(dds))
ret <- intersect(rownames(cd)[cd$tissue == "Retina"], rownames(frac))
stopifnot(length(ret) == 18)

d <- dds[, ret]
d$condition  <- factor(as.character(d$condition), levels = c("Sham", "Diabetic"))
d$time_point <- factor(as.character(d$time_point))
cts  <- colnames(frac)
frac <- frac[ret, cts, drop = FALSE]
stopifnot(!is.null(sizeFactors(d)))

fit_one <- function(extra = NULL) {
  dd <- d
  if (is.null(extra)) {
    design(dd) <- ~ time_point + condition
  } else {
    dd$frac_cov <- as.numeric(scale(extra))
    design(dd) <- ~ time_point + condition + frac_cov
  }
  dd <- DESeq(dd, quiet = TRUE)
  res <- results(dd, contrast = c("condition", "Diabetic", "Sham"), alpha = 0.05)
  sh  <- lfcShrink(dd, coef = "condition_Diabetic_vs_Sham", type = "apeglm", quiet = TRUE)
  data.frame(
    gene = rownames(res), gene_symbol = unname(sym[rownames(res)]),
    baseMean = res$baseMean, log2FoldChange = sh$log2FoldChange,
    log2FoldChange_MLE = res$log2FoldChange, lfcSE = res$lfcSE,
    pvalue = res$pvalue, padj = res$padj, stringsAsFactors = FALSE
  )
}

summary_rows <- list()
ref_res <- fit_one(NULL)
summary_rows[[1]] <- data.frame(
  model = "unadjusted_retina", cell_type = "None", covariate = "None",
  n_samples = ncol(d),
  n_genes_tested = sum(!is.na(ref_res$padj)),
  n_DEG = sum(!is.na(ref_res$padj) & ref_res$padj < 0.05 & abs(ref_res$log2FoldChange) > 0.5),
  r_fraction_condition = NA_real_,
  DEGs_retained_vs_unadjusted = NA_integer_
)
write.csv(ref_res, file.path(outdir, "deconv_unadjusted_retina.csv"), row.names = FALSE)
ref_sig <- ref_res$gene[!is.na(ref_res$padj) & ref_res$padj < 0.05 & abs(ref_res$log2FoldChange) > 0.5]

for (ct in cts) {
  extra <- frac[[ct]]
  r_frac <- suppressWarnings(cor(as.numeric(extra), as.numeric(d$condition == "Diabetic")))
  res_ct <- fit_one(extra)
  sig <- res_ct$gene[!is.na(res_ct$padj) & res_ct$padj < 0.05 & abs(res_ct$log2FoldChange) > 0.5]
  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    model = paste0("adj_", ct), cell_type = ct, covariate = "scale(fraction)",
    n_samples = ncol(d),
    n_genes_tested = sum(!is.na(res_ct$padj)),
    n_DEG = length(sig),
    r_fraction_condition = r_frac,
    DEGs_retained_vs_unadjusted = sum(sig %in% ref_sig)
  )
  write.csv(res_ct, file.path(outdir, paste0("deconv_adj_", ct, ".csv")), row.names = FALSE)
}

summ <- do.call(rbind, summary_rows)
write.csv(summ, file.path(outdir, "deconvolution_summary_recomputed.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(outdir, "sessionInfo_deconv.txt"))
print(summ)
