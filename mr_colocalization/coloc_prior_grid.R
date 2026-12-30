suppressPackageStartupMessages({ library(coloc); library(data.table); library(dplyr) })

ROOT <- Sys.getenv("PROJECT_ROOT", getwd())
RES  <- Sys.getenv("COLOC_RESULTS_DIR", file.path(ROOT, "3_Results", "3_MR_Analysis", "colocalization"))
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

Sys.setenv(MR_ANALYSIS_ROOT = ROOT)
.mr_cfg <- file.path("mr_colocalization", "config.R")
if (!file.exists(.mr_cfg)) .mr_cfg <- "config.R"
source(.mr_cfg)
GWAS_DATA_DIR <- file.path(ROOT, "2_Data", "2_MR")
eqtl_file <- file.path(GWAS_DATA_DIR,
  "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz")
dr_file <- OUTCOMES$DM_RETINOPATHY_R13$file

cat("Loading eQTLGen ...\n")
eqtl <- fread(eqtl_file, header = TRUE)
cat(sprintf("  eQTLGen rows: %d, columns: %s\n", nrow(eqtl), paste(names(eqtl), collapse = ",")))
cat("Loading FinnGen R13 DR GWAS ...\n")
gwas <- fread(dr_file, header = TRUE)
setnames(gwas, "#chrom", "chrom", skip_absent = TRUE)
gwas[, SNP := rsids]

N_GWAS <- OUTCOMES$DM_RETINOPATHY_R13$ntotal
S_GWAS <- OUTCOMES$DM_RETINOPATHY_R13$ncase / N_GWAS
COLOC_WINDOW <- 500000

genes <- c("MST1", "F2RL3", "MAPK13", "AK3", "IRS2", "PRKAB1",
           "CALCRL", "STIM2", "PPP2R2B")
p1_grid <- c(1e-4, 1e-5, 1e-6)
p2_grid <- c(1e-4, 1e-5, 1e-6)

build <- function(g) {
  gp <- unique(eqtl[GeneSymbol == g, .(GeneChr, GenePos)])
  if (nrow(gp) == 0) return(NULL)

  g_chr <- gp$GeneChr[1]; g_bp <- gp$GenePos[1]
  e <- eqtl[GeneSymbol == g & SNPChr == g_chr & abs(SNPPos - g_bp) <= COLOC_WINDOW]
  w <- gwas[chrom == g_chr & abs(pos - g_bp) <= COLOC_WINDOW]
  common <- intersect(e$SNP, w$SNP)
  if (length(common) < 5) return(NULL)
  es <- e[SNP %in% common]; setkey(es, SNP)
  ws <- w[SNP %in% common]; setkey(ws, SNP)
  m <- merge(es, ws, by = "SNP", suffixes = c(".e", ".g"))
  m <- m[!duplicated(SNP)]
  n_eq <- m$NrSamples[1]; if (is.na(n_eq) || n_eq < 100) n_eq <- 31684
  maf <- m$af_alt
  maf[is.na(maf) | maf <= 0] <- 0.01; maf[maf >= 1] <- 0.99
  list(gene = g, chr = g_chr, pos = g_bp, m = m, n_eq = n_eq, maf = maf)
}

quiet_coloc <- function(d1, d2, p1, p2, p12) {

  capture.output(res <- suppressWarnings(
    coloc.abf(dataset1 = d1, dataset2 = d2, p1 = p1, p2 = p2, p12 = p12)),
    file = NULL)
  res
}
grid_rows <- list(); k <- 0
for (g in genes) {
  d <- build(g)
  if (is.null(d)) { cat(sprintf("%-10s SKIP (fewer than 5 common SNPs)\n", g)); next }
  cat(sprintf("%-10s chr%d:%d  %d shared SNPs\n", g, d$chr, d$pos, nrow(d$m)))
  for (p1 in p1_grid) for (p2 in p2_grid) for (meth in c("fixed", "giambartolomei")) {
    p12 <- if (meth == "fixed") 1e-5 else p1 * p2 * 50
    cr <- tryCatch(quiet_coloc(
      list(pvalues = d$m$Pvalue, N = d$n_eq, type = "quant",
           snp = d$m$SNP, MAF = d$maf),
      list(pvalues = d$m$pval, N = N_GWAS, type = "cc",
           s = S_GWAS, snp = d$m$SNP, MAF = d$maf),
      p1, p2, p12), error = function(e) { cat("coloc error:", conditionMessage(e), "\n"); NULL })
    if (is.null(cr)) next
    k <- k + 1
    pp <- cr$summary
    grid_rows[[k]] <- data.frame(
      gene = g, chr = d$chr, pos = d$pos, n_snps = nrow(d$m),
      p1 = p1, p2 = p2, p12 = p12, p12_method = meth,
      PP_H0 = pp["PP.H0.abf"], PP_H1 = pp["PP.H1.abf"],
      PP_H2 = pp["PP.H2.abf"], PP_H3 = pp["PP.H3.abf"],
      PP_H4 = pp["PP.H4.abf"],
      status = ifelse(pp["PP.H4.abf"] >= 0.8, "strong",
               ifelse(pp["PP.H4.abf"] >= 0.5, "moderate",
               ifelse(pp["PP.H4.abf"] >= 0.2, "weak", "no_evidence"))),
      stringsAsFactors = FALSE)
  }
}
grid <- rbindlist(grid_rows)
fwrite(grid, file.path(RES, "coloc_prior_grid_full.csv"))
cat("\n=== MST1 PP.H4 across the full prior grid ===\n")
print(as.data.frame(grid[gene == "MST1", .(p1, p2, p12, p12_method, PP_H4, status)]))

primary <- fread(file.path(RES, "coloc_results.csv"))
chk <- merge(
  unique(grid[, .(gene, n_snps_grid = n_snps)]),
  primary[gene %in% genes, .(gene, n_snps_primary = n_snps, PP_H4_primary = PP_H4)],
  by = "gene", all = TRUE)
chk[, n_snps_match := n_snps_grid == n_snps_primary]
fwrite(chk, file.path(RES, "coloc_grid_vs_primary.csv"))
cat("\n=== SNP-set verification (grid vs primary coloc) ===\n")
print(as.data.frame(chk))

d <- build("MST1")
m <- d$m
gpos_col <- intersect(c("pos", "pos.g", "SNPPos"), names(m))[1]
i_e <- m[, which.min(Pvalue)]
i_g <- m[, which.min(pval)]
out <- data.frame(
  role = c("lead_eQTL", "lead_GWAS"),
  snp = c(m$SNP[i_e], m$SNP[i_g]),
  pos_grch37 = c(m$SNPPos[i_e], m$SNPPos[i_g]),
  pos_grch38 = c(as.numeric(m[[gpos_col]][i_e]), as.numeric(m[[gpos_col]][i_g])),
  p_eqtl = c(m$Pvalue[i_e], m$Pvalue[i_g]),
  p_gwas = c(m$pval[i_e], m$pval[i_g]),
  stringsAsFactors = FALSE)
fwrite(out, file.path(RES, "MST1_lead_snps.csv"))
cat("\n=== MST1 lead SNPs ===\n"); print(as.data.frame(out))

reg <- eqtl[SNPChr == d$chr & abs(SNPPos - d$pos) <= COLOC_WINDOW]
neigh <- reg[, .(n_eqtl_snps = .N, min_p = min(Pvalue),
                 n_snp_p_lt_5e8 = sum(Pvalue < 5e-8)),
             by = GeneSymbol][order(-n_eqtl_snps)]
fwrite(neigh, file.path(RES, "MST1_neighbour_eqtls.csv"))
cat(sprintf("\n=== Genes with eQTLs in chr%d:%d-%d : %d ===\n",
            d$chr, d$pos - COLOC_WINDOW, d$pos + COLOC_WINDOW, nrow(neigh)))
print(head(as.data.frame(neigh), 25))

lead_ids <- unique(out$snp)
shared <- reg[SNP %in% lead_ids,
              .(GeneSymbol, SNP, Pvalue, SNPPos)][order(SNP, Pvalue)]
fwrite(shared, file.path(RES, "MST1_lead_snp_pleiotropic_eqtls.csv"))
cat("\n=== Lead-SNP eQTLs for other genes in the region ===\n")
print(as.data.frame(shared))

cat(sprintf("\nWritten to %s\n", RES))

capture.output(sessionInfo(), file = _si_f)
message("sessionInfo written to ", _si_f)
