PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())

config_file <- file.path("mr_colocalization", "config.R")
if (!file.exists(config_file)) config_file <- "config.R"
if (file.exists(config_file)) source(config_file)
if (!exists("PROJECT_ROOT")) stop("Run from the project root or source config.R first")

suppressPackageStartupMessages({
  library(coloc)
  library(data.table)
  library(dplyr)
})

set.seed(42)

RESULTS_DIR  <- Sys.getenv("COLOC_RESULTS_DIR", file.path(PROJECT_ROOT, "3_Results", "3_MR_Analysis", "colocalization"))
MR_INPUT_DIR  <- file.path(PROJECT_ROOT, "3_Results", "3_MR_Analysis", "gene_level_mr")
GWAS_DATA_DIR <- file.path(PROJECT_ROOT, "2_Data", "2_MR")
MR_ROOT <- file.path(PROJECT_ROOT, "mr_colocalization")
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

cat("=============================================================\n")
cat("Colocalisation Analysis (coloc) — FinnGen R13\n")
cat("=============================================================\n")

mr_summary <- read.csv(file.path(MR_INPUT_DIR, "01_gene_mr_summary.csv"), stringsAsFactors = FALSE)
genes_to_coloc <- mr_summary$gene[!is.na(mr_summary$ivw_pval)]
cat(sprintf("Genes for coloc: %d\n", length(genes_to_coloc)))
if (length(genes_to_coloc) == 0) { cat("Nothing to do.\n"); quit("no") }

eqtl_file <- file.path(GWAS_DATA_DIR,
  "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz")
eqtl_all <- fread(eqtl_file, header = TRUE)
eqtl_all <- eqtl_all[GeneSymbol %in% genes_to_coloc]

dr_file <- OUTCOMES$DM_RETINOPATHY_R13$file
dr_gwas <- fread(dr_file, header = TRUE)
setnames(dr_gwas, "#chrom", "chrom", skip_absent = TRUE)
dr_gwas[, SNP := rsids]

N_GWAS <- OUTCOMES$DM_RETINOPATHY_R13$ntotal
S_GWAS <- OUTCOMES$DM_RETINOPATHY_R13$ncase / OUTCOMES$DM_RETINOPATHY_R13$ntotal

gene_pos <- unique(eqtl_all[, .(GeneSymbol, GeneChr, GenePos)])

COLOC_WINDOW <- 500000
coloc_results <- data.frame()

for (i in seq_along(genes_to_coloc)) {
  gene_sym <- genes_to_coloc[i]
  cat(sprintf("[%3d/%d] %-12s ", i, length(genes_to_coloc), gene_sym))

  gpos <- gene_pos[GeneSymbol == gene_sym]
  if (nrow(gpos) == 0) { cat("no position\n"); next }
  gene_chr <- gpos$GeneChr[1]; gene_pos_bp <- gpos$GenePos[1]

  eqtl_r <- eqtl_all[GeneSymbol == gene_sym & SNPChr == gene_chr &
                      abs(SNPPos - gene_pos_bp) <= COLOC_WINDOW]
  gwas_r <- dr_gwas[chrom == gene_chr & abs(pos - gene_pos_bp) <= COLOC_WINDOW]

  common <- intersect(eqtl_r$SNP, gwas_r$SNP)
  if (length(common) < 5) { cat(sprintf("%d common SNPs\n", length(common))); next }

  eqtl_s <- eqtl_r[SNP %in% common]; setkey(eqtl_s, SNP)
  gwas_s <- gwas_r[SNP %in% common]; setkey(gwas_s, SNP)
  m <- merge(eqtl_s, gwas_s, by="SNP", suffixes=c(".e",".g"))
  m <- m[!duplicated(SNP)]; if (nrow(m) < 5) next

  n_eq <- m$NrSamples[1]; if (is.na(n_eq) || n_eq < 100) n_eq <- 31684
  maf <- m$af_alt; maf[is.na(maf) | maf <= 0] <- 0.01; maf[maf >= 1] <- 0.99

  cres <- tryCatch({
    coloc.abf(
      dataset1 = list(pvalues = m$Pvalue, N = n_eq, type = "quant", snp = m$SNP, MAF = maf),
      dataset2 = list(pvalues = m$pval, N = N_GWAS, type = "cc",
                      s = S_GWAS, snp = m$SNP, MAF = maf))
  }, error = function(e) { cat(sprintf("ERR:%s\n", e$message)); NULL })
  if (is.null(cres)) next

  pp <- cres$summary
  pp4 <- pp["PP.H4.abf"]
  coloc_results <- rbind(coloc_results, data.frame(
    gene=gene_sym, chr=gene_chr, pos=gene_pos_bp, n_snps=nrow(m),
    PP_H0=pp["PP.H0.abf"], PP_H1=pp["PP.H1.abf"], PP_H2=pp["PP.H2.abf"],
    PP_H3=pp["PP.H3.abf"], PP_H4=pp4,
    coloc_status=ifelse(pp4>=0.8,"strong",ifelse(pp4>=0.5,"moderate",
                    ifelse(pp4>=0.2,"weak","no_evidence"))),
    stringsAsFactors=FALSE))
  cat(sprintf("PP4=%.3f [%s]\n", pp4,
    ifelse(pp4>=0.8,"STRONG",ifelse(pp4>=0.5,"MODERATE",ifelse(pp4>=0.2,"weak","none")))))
}

if (nrow(coloc_results) > 0) {
  write.csv(coloc_results, file.path(RESULTS_DIR, "coloc_results.csv"), row.names = FALSE)
  interp <- data.frame(
    PP_H4_threshold = c(0.8, 0.5, 0.2),
    interpretation = c("Strong","Moderate","Weak"),
    n_genes = c(sum(coloc_results$PP_H4>=0.8), sum(coloc_results$PP_H4>=0.5 & coloc_results$PP_H4<0.8),
                sum(coloc_results$PP_H4>=0.2 & coloc_results$PP_H4<0.5)),
    recommendation = c("Shared causal variant","Some evidence, validate","Distinct variants"),
    stringsAsFactors=FALSE)
  write.csv(interp, file.path(RESULTS_DIR, "coloc_interpretation.csv"), row.names = FALSE)
  cat(sprintf("\nSummary: %d genes | Strong:%d Mod:%d Weak:%d\n",
    nrow(coloc_results), interp$n_genes[1], interp$n_genes[2], interp$n_genes[3]))
}

cat("\n=============================================================\n")
cat("Colocalisation Analysis (R13) complete!\n")
cat("=============================================================\n")
